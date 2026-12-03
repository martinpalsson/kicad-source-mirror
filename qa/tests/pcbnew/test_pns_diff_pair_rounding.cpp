/*
 * This program source code file is part of KiCad, a free EDA CAD application.
 *
 * Copyright The KiCad Developers, see AUTHORS.txt for contributors.
 *
 * This program is free software; you can redistribute it and/or
 * modify it under the terms of the GNU General Public License
 * as published by the Free Software Foundation; either version 2
 * of the License, or (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#include <qa_utils/wx_utils/unit_test_utils.h>

#include <board.h>
#include <board_design_settings.h>
#include <drc/drc_engine.h>
#include <footprint.h>
#include <netclass.h>
#include <netinfo.h>
#include <pad.h>
#include <pcb_track.h>
#include <project/net_settings.h>
#include <settings/settings_manager.h>

#include <router/pns_diff_pair.h>
#include <router/pns_diff_pair_placer.h>
#include <router/pns_diff_pair_rounding.h>
#include <router/pns_drag_algo.h>
#include <router/pns_kicad_iface.h>
#include <router/pns_line.h>
#include <router/pns_meander_placer_base.h>
#include <router/pns_node.h>
#include <router/pns_router.h>
#include <router/pns_routing_settings.h>
#include <router/pns_sizes_settings.h>
#include <router/pns_segment.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <memory>
#include <random>
#include <set>
#include <vector>


namespace
{

constexpr int    WIDTH = 150000;
constexpr int    GAP = 150000;
constexpr int    SPACING = WIDTH + GAP;
constexpr int    CLEARANCE = 100000;
constexpr double GAP_TOLERANCE = 10.0;


struct GAP_RANGE
{
    double m_min = std::numeric_limits<double>::max();
    double m_max = 0.0;
    int    m_samples = 0;
};


std::vector<VECTOR2D> sampleChain( const SHAPE_LINE_CHAIN& aChain )
{
    std::vector<VECTOR2D> points;
    ssize_t               lastArc = -1;

    auto sampleArc = [&points]( const SHAPE_ARC& aArc )
    {
        VECTOR2D  p0( aArc.GetP0() );
        VECTOR2D  mid( aArc.GetArcMid() );
        VECTOR2D  p1( aArc.GetP1() );
        VECTOR2D  a = mid - p0;
        VECTOR2D  b = p1 - p0;
        double    d = 2.0 * a.Cross( b );
        VECTOR2D  center = p0 + VECTOR2D( b.y * a.SquaredEuclideanNorm() - a.y * b.SquaredEuclideanNorm(),
                                          a.x * b.SquaredEuclideanNorm() - b.x * a.SquaredEuclideanNorm() ) / d;
        double    radius = ( p0 - center ).EuclideanNorm();
        double    start = std::atan2( p0.y - center.y, p0.x - center.x );
        double    sweep = std::remainder( std::atan2( p1.y - center.y, p1.x - center.x ) - start, 2.0 * M_PI );
        const int steps = 200;

        for( int i = 0; i <= steps; i++ )
        {
            double angle = start + sweep * i / steps;
            points.emplace_back( center.x + radius * std::cos( angle ), center.y + radius * std::sin( angle ) );
        }
    };

    for( int i = 0; i < aChain.SegmentCount(); i++ )
    {
        if( aChain.IsArcSegment( i ) )
        {
            ssize_t arc = aChain.ArcIndex( i );

            if( arc != lastArc )
                sampleArc( aChain.Arc( arc ) );

            lastArc = arc;
            continue;
        }

        lastArc = -1;

        VECTOR2D a( aChain.CSegment( i ).A );
        VECTOR2D b( aChain.CSegment( i ).B );
        int      steps = std::max( 1, static_cast<int>( ( b - a ).EuclideanNorm() / 50000.0 ) );

        for( int j = 0; j <= steps; j++ )
            points.push_back( a + ( b - a ) * ( static_cast<double>( j ) / steps ) );
    }

    return points;
}


std::vector<std::vector<VECTOR2D>> sampleNet( PNS::NODE* aNode, PNS::NET_HANDLE aNet )
{
    std::vector<std::vector<VECTOR2D>> lines;
    std::set<PNS::ITEM*>               items;

    aNode->AllItemsInNet( aNet, items, PNS::ITEM::SEGMENT_T | PNS::ITEM::ARC_T );

    for( PNS::ITEM* item : items )
    {
        SHAPE_LINE_CHAIN chain;

        if( item->OfKind( PNS::ITEM::ARC_T ) )
        {
            chain.Append( *static_cast<const SHAPE_ARC*>( item->Shape( -1 ) ) );
        }
        else
        {
            chain.Append( static_cast<PNS::SEGMENT*>( item )->Seg().A );
            chain.Append( static_cast<PNS::SEGMENT*>( item )->Seg().B );
        }

        lines.push_back( sampleChain( chain ) );
    }

    return lines;
}


double distanceToPolyline( const VECTOR2D& aPoint, const std::vector<VECTOR2D>& aLine )
{
    double best = std::numeric_limits<double>::max();

    for( size_t i = 0; i + 1 < aLine.size(); i++ )
    {
        VECTOR2D d = aLine[i + 1] - aLine[i];
        double   length = d.SquaredEuclideanNorm();
        double   t = length > 0.0 ? std::clamp( ( aPoint - aLine[i] ).Dot( d ) / length, 0.0, 1.0 ) : 0.0;

        best = std::min( best, ( aPoint - aLine[i] - d * t ).SquaredEuclideanNorm() );
    }

    return std::sqrt( best );
}


void measureGapOneWay( const std::vector<VECTOR2D>& aFrom, const std::vector<VECTOR2D>& aTo, GAP_RANGE& aRange )
{
    std::vector<double> distances;

    for( const VECTOR2D& point : aFrom )
        distances.push_back( distanceToPolyline( point, aTo ) );

    auto coupled = []( double aDistance )
    {
        return std::abs( aDistance - SPACING ) <= GAP_TOLERANCE;
    };

    auto first = std::find_if( distances.begin(), distances.end(), coupled );
    auto last = std::find_if( distances.rbegin(), distances.rend(), coupled ).base();

    for( auto it = first; it < last; ++it )
    {
        aRange.m_min = std::min( aRange.m_min, *it - WIDTH );
        aRange.m_max = std::max( aRange.m_max, *it - WIDTH );
        aRange.m_samples++;
    }
}


GAP_RANGE measureGap( const SHAPE_LINE_CHAIN& aP, const SHAPE_LINE_CHAIN& aN )
{
    GAP_RANGE             range;
    std::vector<VECTOR2D> p = sampleChain( aP );
    std::vector<VECTOR2D> n = sampleChain( aN );

    measureGapOneWay( p, n, range );
    measureGapOneWay( n, p, range );

    return range;
}


GAP_RANGE measureCommitted( PNS::NODE* aNode, PNS::NET_HANDLE aP, PNS::NET_HANDLE aN, double aIgnoreBeyond,
                            double aMinX = -std::numeric_limits<double>::max(),
                            double aMaxX = std::numeric_limits<double>::max() )
{
    GAP_RANGE                          range;
    std::vector<std::vector<VECTOR2D>> p = sampleNet( aNode, aP );
    std::vector<std::vector<VECTOR2D>> n = sampleNet( aNode, aN );

    auto oneWay = [&]( const std::vector<std::vector<VECTOR2D>>& aFrom,
                       const std::vector<std::vector<VECTOR2D>>& aTo )
    {
        for( const std::vector<VECTOR2D>& line : aFrom )
        {
            for( const VECTOR2D& point : line )
            {
                if( point.x < aMinX || point.x > aMaxX )
                    continue;

                double best = std::numeric_limits<double>::max();

                for( const std::vector<VECTOR2D>& other : aTo )
                    best = std::min( best, distanceToPolyline( point, other ) );

                if( best > aIgnoreBeyond )
                    continue;

                range.m_min = std::min( range.m_min, best - WIDTH );
                range.m_max = std::max( range.m_max, best - WIDTH );
                range.m_samples++;
            }
        }
    };

    oneWay( p, n );
    oneWay( n, p );

    return range;
}


int countArcs( PNS::NODE* aNode, PNS::NET_HANDLE aNet )
{
    std::set<PNS::ITEM*> items;
    aNode->AllItemsInNet( aNet, items, PNS::ITEM::ARC_T );
    return static_cast<int>( items.size() );
}


int countTinySegments( const SHAPE_LINE_CHAIN& aChain )
{
    int count = 0;

    for( int i = 0; i < aChain.SegmentCount(); i++ )
        count += !aChain.IsArcSegment( i ) && aChain.CSegment( i ).Length() < 10 ? 1 : 0;

    return count;
}


int countTinySegments( PNS::NODE* aNode, PNS::NET_HANDLE aNet )
{
    std::set<PNS::ITEM*> items;
    int                  count = 0;

    aNode->AllItemsInNet( aNet, items, PNS::ITEM::SEGMENT_T );

    for( PNS::ITEM* item : items )
        count += static_cast<PNS::SEGMENT*>( item )->Seg().Length() < 10 ? 1 : 0;

    return count;
}


int countLooseEnds( PNS::NODE* aNode, PNS::NET_HANDLE aNet )
{
    std::set<PNS::ITEM*> items;
    int                  count = 0;

    aNode->AllItemsInNet( aNet, items, PNS::ITEM::SEGMENT_T | PNS::ITEM::ARC_T );

    for( PNS::ITEM* item : items )
    {
        for( int i = 0; i < 2; i++ )
        {
            const PNS::JOINT* joint = aNode->FindJoint( item->Anchor( i ), item );
            count += joint && joint->LinkCount() == 1 ? 1 : 0;
        }
    }

    return count;
}


bool isRealCollision( PNS::NODE* aNode, PNS::ITEM* aItem )
{
    PNS::NODE::OPT_OBSTACLE obstacle = aNode->CheckColliding( aItem );

    if( !obstacle )
        return false;

    const int clearance = aNode->GetClearance( aItem, obstacle->m_item, false );
    int       actual = 0;
    VECTOR2I  location;

    if( !aItem->Shape( -1 )->Collide( obstacle->m_item->Shape( -1 ), clearance - GAP_TOLERANCE, &actual,
                                      &location ) )
    {
        return false;
    }

    BOOST_TEST_MESSAGE( "collision actual " << actual << " clearance " << clearance << " at " << location << " kind "
                                            << aItem->KindStr() << " with " << obstacle->m_item->KindStr() );
    return true;
}


struct DIFF_PAIR_ROUNDING_FIXTURE
{
    DIFF_PAIR_ROUNDING_FIXTURE() :
            m_board( std::make_unique<BOARD>() ),
            m_settings( nullptr, "" )
    {
        BOARD_DESIGN_SETTINGS& bds = m_board->GetDesignSettings();
        bds.m_NetSettings->GetDefaultNetclass()->SetClearance( CLEARANCE );
        bds.m_MinClearance = CLEARANCE;
        bds.m_DRCEngine = std::make_shared<DRC_ENGINE>( m_board.get(), &bds );
        bds.m_DRCEngine->InitEngine( wxFileName() );
        m_board->Add( new NETINFO_ITEM( m_board.get(), wxT( "/D+" ), 1 ) );
        m_board->Add( new NETINFO_ITEM( m_board.get(), wxT( "/D-" ), 2 ) );
        m_board->Add( new NETINFO_ITEM( m_board.get(), wxT( "/X" ), 3 ) );
        AddTrack( VECTOR2I( -2000000, -SPACING / 2 ), VECTOR2I( 0, -SPACING / 2 ), 1 );
        AddTrack( VECTOR2I( -2000000, SPACING / 2 ), VECTOR2I( 0, SPACING / 2 ), 2 );
    }

    PCB_TRACK* AddTrack( const VECTOR2I& aStart, const VECTOR2I& aEnd, int aNet )
    {
        PCB_TRACK* track = new PCB_TRACK( m_board.get() );
        track->SetStart( aStart );
        track->SetEnd( aEnd );
        track->SetWidth( WIDTH );
        track->SetLayer( F_Cu );
        track->SetNetCode( aNet );
        m_board->Add( track );
        m_tracks.push_back( track );
        return track;
    }

    void Start( DIRECTION_45::CORNER_MODE aCorner, PNS::PNS_MODE aMode, BOARD_CONNECTED_ITEM* aFrom = nullptr )
    {
        m_settings.SetCornerMode( aCorner );
        m_settings.SetMode( aMode );
        m_router.reset();
        m_router = std::make_unique<PNS::ROUTER>();
        m_iface.SetBoard( m_board.get() );
        m_router->SetInterface( &m_iface );
        m_router->ClearWorld();
        m_router->SyncWorld();
        m_router->LoadSettings( &m_settings );
        m_router->SetMode( PNS::PNS_MODE_ROUTE_DIFF_PAIR );

        PNS::SIZES_SETTINGS sizes( m_router->Sizes() );
        sizes.SetDiffPairWidth( WIDTH );
        sizes.SetDiffPairGap( GAP );
        sizes.SetTrackWidth( WIDTH );
        sizes.SetTrackWidthIsExplicit( true );
        m_router->UpdateSizes( sizes );

        VECTOR2I   start = aFrom ? aFrom->GetPosition() : m_tracks[0]->GetEnd();
        PNS::ITEM* startItem = m_router->GetWorld()->FindItemByParent( aFrom ? aFrom : m_tracks[0] );
        BOOST_REQUIRE( startItem );
        BOOST_REQUIRE_MESSAGE( m_router->StartRouting( start, startItem, 0 ), m_router->FailureReason() );
        m_router->UpdateSizes( sizes );
    }

    void ReplaceWithRoundedPair()
    {
        for( PCB_TRACK* track : m_tracks )
        {
            m_board->Remove( track );
            delete track;
        }

        m_tracks.clear();

        BOARD_DESIGN_SETTINGS& bds = m_board->GetDesignSettings();
        bds.m_NetSettings->GetDefaultNetclass()->SetDiffPairGap( GAP );
        bds.m_DRCEngine->InitEngine( wxFileName() );

        const SHAPE_LINE_CHAIN p( { { -1000000, -1000000 },
                                    { 0, 0 },
                                    { 6000000, 0 },
                                    { 12000000, 6000000 },
                                    { 20000000, 6000000 },
                                    { 21000000, 5000000 } } );
        const SHAPE_LINE_CHAIN n( { { -1000000, 1000000 + SPACING },
                                    { 0, SPACING },
                                    { 5875736, SPACING },
                                    { 11875736, 6000000 + SPACING },
                                    { 20000000, 6000000 + SPACING },
                                    { 21000000, 7000000 + SPACING } } );

        PNS::DP_ROUNDING_PARAMS params;
        params.m_spacing = SPACING;
        params.m_tolerance = 1000;
        params.m_maxInnerRadius = 1200000;

        PNS::DP_ROUNDING_RESULT rounded = PNS::RoundDiffPairCorners( p, n, params );
        BOOST_REQUIRE_EQUAL( rounded.m_roundedCorners, 2 );
        BOOST_REQUIRE_EQUAL( rounded.m_laneCorners, 4 );
        BOOST_REQUIRE_EQUAL( rounded.m_p.ArcCount(), 4 );
        BOOST_REQUIRE_EQUAL( rounded.m_n.ArcCount(), 4 );

        AddChain( rounded.m_p, 1 );
        AddChain( rounded.m_n, 2 );
    }

    void AddChain( const SHAPE_LINE_CHAIN& aChain, int aNet )
    {
        for( int i = 0; i < aChain.SegmentCount(); )
        {
            if( !aChain.IsArcSegment( i ) )
            {
                AddTrack( aChain.CSegment( i ).A, aChain.CSegment( i ).B, aNet );
                i++;
                continue;
            }

            const ssize_t index = aChain.ArcIndex( i );
            PCB_ARC*      arc = new PCB_ARC( m_board.get(), &aChain.Arc( index ) );

            arc->SetWidth( WIDTH );
            arc->SetLayer( F_Cu );
            arc->SetNetCode( aNet );
            m_board->Add( arc );
            m_tracks.push_back( arc );

            while( i < aChain.SegmentCount() && aChain.IsArcSegment( i ) && aChain.ArcIndex( i ) == index )
                i++;
        }
    }

    void LoadRouter( PNS::PNS_MODE aMode )
    {
        m_settings.SetMode( aMode );
        m_router.reset();
        m_router = std::make_unique<PNS::ROUTER>();
        m_iface.SetBoard( m_board.get() );
        m_router->SetInterface( &m_iface );
        m_router->ClearWorld();
        m_router->SyncWorld();
        m_router->LoadSettings( &m_settings );
    }

    PNS::DIFF_PAIR Trace() const
    {
        return static_cast<PNS::DIFF_PAIR_PLACER*>( m_router->Placer() )->CurrentTrace();
    }

    ~DIFF_PAIR_ROUNDING_FIXTURE()
    {
        if( m_router )
            m_router->StopRouting();
    }

    SETTINGS_MANAGER             m_settingsManager;
    std::unique_ptr<BOARD>       m_board;
    PNS::ROUTING_SETTINGS        m_settings;
    PNS_KICAD_IFACE_BASE         m_iface;
    std::unique_ptr<PNS::ROUTER> m_router;
    std::vector<PCB_TRACK*>      m_tracks;
};


const std::vector<VECTOR2I> TARGETS = { { 6000000, 3000000 },  { 6000000, -3000000 }, { 3000000, 6000000 },
                                        { 3000000, -6000000 }, { 8000000, 1500000 },  { 8000000, -1500000 },
                                        { 5000000, 5000000 },  { 4000000, -4200000 } };

const std::vector<PNS::PNS_MODE> MODES = { PNS::RM_MarkObstacles, PNS::RM_Walkaround, PNS::RM_Shove };

}


BOOST_FIXTURE_TEST_SUITE( PnsDiffPairRounding, DIFF_PAIR_ROUNDING_FIXTURE )


BOOST_AUTO_TEST_CASE( MitredGapBaseline )
{
    for( PNS::PNS_MODE mode : MODES )
    {
        Start( DIRECTION_45::MITERED_45, mode );

        for( const VECTOR2I& target : TARGETS )
        {
            BOOST_TEST_CONTEXT( "mode " << mode << " target " << target )
            {
                m_router->Move( target, nullptr );
                PNS::DIFF_PAIR trace = Trace();
                BOOST_REQUIRE_GT( trace.CP().SegmentCount(), 0 );
                BOOST_CHECK_EQUAL( trace.CP().ArcCount() + trace.CN().ArcCount(), 0 );

                GAP_RANGE gap = measureGap( trace.CP(), trace.CN() );
                BOOST_TEST_MESSAGE( "mitred mode " << mode << " target " << target << " gap " << gap.m_min << " - "
                                                   << gap.m_max << " P " << trace.CP().Format() << " N "
                                                   << trace.CN().Format() );
            }
        }

        m_router->StopRouting();
    }
}


BOOST_AUTO_TEST_CASE( RoundedGapIsConstant )
{
    for( PNS::PNS_MODE mode : MODES )
    {
        Start( DIRECTION_45::ROUNDED_45, mode );

        for( const VECTOR2I& target : TARGETS )
        {
            BOOST_TEST_CONTEXT( "mode " << mode << " target " << target )
            {
                m_router->Move( target, nullptr );
                PNS::DIFF_PAIR trace = Trace();
                BOOST_REQUIRE_GT( trace.CP().SegmentCount(), 0 );
                BOOST_CHECK_GT( trace.CP().ArcCount(), 0 );
                BOOST_CHECK_GT( trace.CN().ArcCount(), 0 );

                GAP_RANGE gap = measureGap( trace.CP(), trace.CN() );
                BOOST_TEST_MESSAGE( "rounded mode " << mode << " target " << target << " gap " << gap.m_min << " - "
                                                    << gap.m_max << " samples " << gap.m_samples << " P "
                                                    << trace.CP().Format() << " N "
                                                    << trace.CN().Format() );
                BOOST_CHECK_SMALL( gap.m_min - GAP, GAP_TOLERANCE );
                BOOST_CHECK_SMALL( gap.m_max - GAP, GAP_TOLERANCE );
            }
        }

        m_router->StopRouting();
    }
}


BOOST_AUTO_TEST_CASE( MitredSweepForComparison )
{
    Start( DIRECTION_45::MITERED_45, PNS::RM_MarkObstacles );

    std::mt19937 rng( 1 );

    for( int i = 0; i < 400; i++ )
    {
        VECTOR2I target( static_cast<int>( rng() % 12000000 ) - 1000000,
                         static_cast<int>( rng() % 12000000 ) - 6000000 );

        m_router->Move( target, nullptr );
        PNS::DIFF_PAIR trace = Trace();
        GAP_RANGE      gap = measureGap( trace.CP(), trace.CN() );

        if( gap.m_min < GAP - 1000 || gap.m_max > GAP + 25000 )
        {
            BOOST_TEST_MESSAGE( "mitred outlier " << target << " gap " << gap.m_min << " - " << gap.m_max );
        }
    }
}


BOOST_AUTO_TEST_CASE( RoundedSweep )
{
    for( PNS::PNS_MODE mode : MODES )
    {
        Start( DIRECTION_45::ROUNDED_45, mode );

        std::mt19937 rng( 1 );
        int          routed = 0;
        int          withArcs = 0;
        int          bad = 0;
        int          endsOnArc = 0;
        int          uTurns = 0;
        double       worst = 0.0;

        for( int i = 0; i < 400; i++ )
        {
            VECTOR2I target( static_cast<int>( rng() % 12000000 ) - 1000000,
                             static_cast<int>( rng() % 12000000 ) - 6000000 );

            m_router->Move( target, nullptr );
            PNS::DIFF_PAIR trace = Trace();

            if( trace.CP().SegmentCount() == 0 )
                continue;

            routed++;
            withArcs += trace.CP().ArcCount() > 0 ? 1 : 0;
            endsOnArc += trace.CP().IsArcSegment( trace.CP().SegmentCount() - 1 ) ? 1 : 0;
            endsOnArc += trace.CN().IsArcSegment( trace.CN().SegmentCount() - 1 ) ? 1 : 0;

            GAP_RANGE gap = measureGap( trace.CP(), trace.CN() );
            double    error = std::max( GAP - gap.m_min, gap.m_max - GAP );

            BOOST_CHECK_EQUAL( countTinySegments( trace.CP() ) + countTinySegments( trace.CN() ), 0 );

            BOOST_CHECK_GT( gap.m_min, GAP - GAP_TOLERANCE );
            BOOST_CHECK_LT( gap.m_max, GAP + 24800.0 );

            if( error > GAP_TOLERANCE && target.x < 0 )
            {
                uTurns++;
            }
            else if( error > GAP_TOLERANCE )
            {
                bad++;
                BOOST_TEST_MESSAGE( "bad mode " << mode << " target " << target << " gap " << gap.m_min << " - "
                                                << gap.m_max << " P " << trace.CP().Format() << " N "
                                                << trace.CN().Format() );
            }
            else
            {
                worst = std::max( worst, error );
            }
        }

        BOOST_TEST_MESSAGE( "sweep mode " << mode << " routed " << routed << " with arcs " << withArcs << " bad "
                                          << bad << " worst of good " << worst << " ends on arc " << endsOnArc << " u-turns not rounded "
                                          << uTurns );
        BOOST_CHECK_EQUAL( bad, 0 );
        BOOST_CHECK_EQUAL( endsOnArc, 0 );
        m_router->StopRouting();
    }
}


BOOST_AUTO_TEST_CASE( SeveralClicks )
{
    const std::vector<VECTOR2I> clicks = { { 4000000, 2000000 }, { 5000000, 6000000 }, { 9000000, 9000000 },
                                           { 14000000, 8000000 } };

    for( PNS::PNS_MODE mode : MODES )
    {
        Start( DIRECTION_45::ROUNDED_45, mode );

        PNS::NET_HANDLE netP = m_board->FindNet( 1 );
        PNS::NET_HANDLE netN = m_board->FindNet( 2 );
        int             arcs = 0;

        for( const VECTOR2I& click : clicks )
        {
            BOOST_TEST_CONTEXT( "mode " << mode << " click " << click )
            {
                m_router->Move( click, nullptr );
                PNS::DIFF_PAIR trace = Trace();
                arcs += static_cast<int>( trace.CP().ArcCount() );
                BOOST_REQUIRE_GT( trace.CP().SegmentCount(), 0 );
                BOOST_CHECK( !m_router->FixRoute( click, nullptr, false, false ) );
                BOOST_REQUIRE( m_router->RoutingInProgress() );

                PNS::NODE* world = m_router->GetWorld();
                GAP_RANGE  gap = measureCommitted( world, netP, netN, 2.0 * SPACING );
                BOOST_TEST_MESSAGE( "clicks mode " << mode << " " << click << " arcs P " << countArcs( world, netP )
                                                   << " N " << countArcs( world, netN ) << " expected " << arcs
                                                   << " gap " << gap.m_min << " - " << gap.m_max << " P "
                                                   << trace.CP().Format() );
                BOOST_CHECK_EQUAL( countTinySegments( world, netP ) + countTinySegments( world, netN ), 0 );
                BOOST_CHECK_EQUAL( countArcs( world, netP ), arcs );
                BOOST_CHECK_EQUAL( countArcs( world, netN ), arcs );
                BOOST_CHECK_SMALL( gap.m_min - GAP, GAP_TOLERANCE );
                BOOST_CHECK_SMALL( gap.m_max - GAP, GAP_TOLERANCE );
            }
        }

        m_router->StopRouting();
    }
}


BOOST_AUTO_TEST_CASE( ObstaclesAtTheBend )
{
    const VECTOR2I target( 6000000, 3000000 );
    const VECTOR2D outward( std::sin( M_PI / 8.0 ), -std::cos( M_PI / 8.0 ) );

    Start( DIRECTION_45::MITERED_45, PNS::RM_MarkObstacles );
    m_router->Move( target, nullptr );
    const VECTOR2D outerVertex( Trace().CP().CPoint( 1 ) );
    const VECTOR2D innerVertex( Trace().CN().CPoint( 1 ) );
    m_router->StopRouting();

    struct OBSTACLE_CASE
    {
        const char* m_name;
        VECTOR2D    m_position;
        bool        m_mitredFits;
        bool        m_roundedFits;
    };

    const std::vector<OBSTACLE_CASE> cases = {
        { "outside, only the sharp corner hits", outerVertex + outward * 200000.0, false, true },
        { "inside, only the arc hits", innerVertex - outward * 290000.0, true, false }
    };

    for( const OBSTACLE_CASE& obstacle : cases )
    {
        PCB_TRACK* track = AddTrack( VECTOR2I( obstacle.m_position ),
                                     VECTOR2I( obstacle.m_position ) + VECTOR2I( 1000, 0 ), 3 );

        for( DIRECTION_45::CORNER_MODE corner : { DIRECTION_45::MITERED_45, DIRECTION_45::ROUNDED_45 } )
        {
            for( PNS::PNS_MODE mode : MODES )
            {
                BOOST_TEST_CONTEXT( obstacle.m_name << " corner " << corner << " mode " << mode )
                {
                    Start( corner, mode );
                    m_router->Move( target, nullptr );
                    PNS::DIFF_PAIR trace = Trace();
                    GAP_RANGE      gap = measureGap( trace.CP(), trace.CN() );

                    PNS::ITEM* obstacleItem = m_router->GetWorld()->FindItemByParent( track );
                    BOOST_REQUIRE( obstacleItem );
                    BOOST_REQUIRE_EQUAL( m_router->GetRuleResolver()->Clearance( obstacleItem, &trace.PLine(), false ),
                                         CLEARANCE );

                    m_router->FixRoute( target, nullptr, false, false );
                    PNS::NODE*           world = m_router->GetWorld();
                    std::set<PNS::ITEM*> items;
                    world->AllItemsInNet( m_board->FindNet( 1 ), items );
                    world->AllItemsInNet( m_board->FindNet( 2 ), items );
                    bool fits = items.size() > 2;
                    int  collisions = 0;

                    for( PNS::ITEM* item : items )
                        collisions += world->CheckColliding( item ) ? 1 : 0;

                    BOOST_TEST_MESSAGE( obstacle.m_name << " corner " << corner << " mode " << mode << " fits " << fits
                                                        << " collisions " << collisions << " arcs P "
                                                        << trace.CP().ArcCount() << " N " << trace.CN().ArcCount()
                                                        << " gap " << gap.m_min << " - " << gap.m_max << " P "
                                                        << trace.CP().Format() << " N " << trace.CN().Format() );
                    BOOST_CHECK_EQUAL( collisions, 0 );

                    if( mode == PNS::RM_MarkObstacles )
                    {
                        BOOST_CHECK_EQUAL(
                                fits, corner == DIRECTION_45::ROUNDED_45 ? obstacle.m_roundedFits
                                                                         : obstacle.m_mitredFits );
                    }
                    else if( corner == DIRECTION_45::ROUNDED_45 && fits )
                    {
                        BOOST_CHECK_SMALL( gap.m_min - GAP, GAP_TOLERANCE );
                        BOOST_CHECK_SMALL( gap.m_max - GAP, GAP_TOLERANCE );
                    }

                    m_router->StopRouting();
                }
            }
        }

        m_board->Remove( track );
        m_tracks.pop_back();
        delete track;
    }
}


BOOST_AUTO_TEST_CASE( RandomObstacles )
{
    for( PNS::PNS_MODE mode : MODES )
    {
        int mitredFitting = 0;
        int mitredPinched = 0;

        for( DIRECTION_45::CORNER_MODE corner : { DIRECTION_45::MITERED_45, DIRECTION_45::ROUNDED_45 } )
        {
            std::mt19937 rng( 7 );
            int          fitting = 0;
            int          collisions = 0;
            int          pinched = 0;
            int          widened = 0;
            int          withArcs = 0;
            double       worstMax = 0.0;
            double       worstMin = GAP;

            for( int round = 0; round < 100; round++ )
            {
                const VECTOR2I target( 6000000 + static_cast<int>( rng() % 4000000 ),
                                       static_cast<int>( rng() % 8000000 ) - 4000000 );
                int            added = 0;

                for( int i = 0; i < 4; i++ )
                {
                    VECTOR2I     start( 1500000 + static_cast<int>( rng() % 3500000 ),
                                        static_cast<int>( rng() % 6000000 ) - 3000000 );
                    DIRECTION_45 direction( static_cast<DIRECTION_45::Directions>( rng() % 8 ) );
                    int          length = 500000 + static_cast<int>( rng() % 1000000 );
                    VECTOR2I     end = start + direction.ToVector().Resize( length );

                    AddTrack( start, end, 3 );
                    added++;
                }

                Start( corner, mode );

                for( int step = 1; step <= 4; step++ )
                    m_router->Move( target * step / 4, nullptr );

                PNS::DIFF_PAIR trace = Trace();

                m_router->FixRoute( target, nullptr, false, false );
                PNS::NODE*           world = m_router->GetWorld();
                std::set<PNS::ITEM*> items;
                world->AllItemsInNet( m_board->FindNet( 1 ), items );
                world->AllItemsInNet( m_board->FindNet( 2 ), items );

                if( items.size() > 2 )
                {
                    fitting++;
                    withArcs += trace.CP().ArcCount() > 0 ? 1 : 0;

                    for( PNS::ITEM* item : items )
                        collisions += isRealCollision( world, item ) ? 1 : 0;

                    BOOST_CHECK_EQUAL( countTinySegments( trace.CP() ) + countTinySegments( trace.CN() ), 0 );
                    BOOST_CHECK_EQUAL( countTinySegments( world, m_board->FindNet( 1 ) ) + countTinySegments( world, m_board->FindNet( 2 ) ), 0 );

                    GAP_RANGE gap = measureGap( trace.CP(), trace.CN() );

                    pinched += gap.m_min < GAP - GAP_TOLERANCE ? 1 : 0;
                    widened += gap.m_max > GAP + GAP_TOLERANCE ? 1 : 0;
                    worstMin = std::min( worstMin, gap.m_min );
                    worstMax = std::max( worstMax, gap.m_max );

                    if( corner == DIRECTION_45::ROUNDED_45
                        && ( gap.m_min < GAP - GAP_TOLERANCE || gap.m_max > GAP + GAP_TOLERANCE ) )
                    {
                        BOOST_TEST_MESSAGE( "obstacle gap mode " << mode << " round " << round << " gap " << gap.m_min
                                                                 << " - " << gap.m_max << " P " << trace.CP().Format()
                                                                 << " N " << trace.CN().Format() );
                    }
                }

                m_router->StopRouting();
                m_router.reset();

                for( int i = 0; i < added; i++ )
                {
                    PCB_TRACK* track = m_tracks.back();
                    m_tracks.pop_back();
                    m_board->Remove( track );
                    delete track;
                }
            }

            BOOST_TEST_MESSAGE( "campaign mode " << mode << " corner " << corner << " fitting " << fitting
                                                 << " with arcs " << withArcs << " collisions " << collisions
                                                 << " pinched " << pinched << " widened " << widened << " gap "
                                                 << worstMin << " - " << worstMax );
            BOOST_CHECK_EQUAL( collisions, 0 );

            if( corner == DIRECTION_45::MITERED_45 )
            {
                mitredFitting = fitting;
                mitredPinched = pinched;
                continue;
            }

            BOOST_CHECK_GE( fitting, mitredFitting );
            BOOST_CHECK_GT( withArcs, 0 );

            if( mode == PNS::RM_Walkaround )
            {
                BOOST_CHECK_LE( pinched, mitredPinched );
            }
            else
            {
                BOOST_CHECK_EQUAL( pinched, 0 );
                BOOST_CHECK_EQUAL( widened, 0 );
            }
        }
    }
}


BOOST_AUTO_TEST_CASE( PadsAndVias )
{
    auto addPad = [&]( const VECTOR2I& aPosition, int aNet )
    {
        FOOTPRINT* footprint = new FOOTPRINT( m_board.get() );
        footprint->SetPosition( aPosition );
        PAD* pad = new PAD( footprint );
        pad->SetShape( PADSTACK::ALL_LAYERS, PAD_SHAPE::RECTANGLE );
        pad->SetSize( PADSTACK::ALL_LAYERS, VECTOR2I( 800000, 300000 ) );
        pad->SetAttribute( PAD_ATTRIB::SMD );
        pad->SetLayerSet( LSET( { F_Cu } ) );
        pad->SetPosition( aPosition );
        pad->SetNetCode( aNet );
        footprint->Add( pad );
        m_board->Add( footprint );
        return pad;
    };

    PAD* padP = addPad( VECTOR2I( 0, 9750000 ), 1 );
    addPad( VECTOR2I( 0, 10250000 ), 2 );

    for( PNS::PNS_MODE mode : MODES )
    {
        for( bool via : { false, true } )
        {
            int routed = 0;
            int withArcs = 0;
            int bad = 0;
            int endsOnArc = 0;
            int leadInArcs = 0;

            Start( DIRECTION_45::ROUNDED_45, mode, padP );

            if( via )
                m_router->ToggleViaPlacement();

            std::mt19937 rng( 3 );

            for( int i = 0; i < 100; i++ )
            {
                VECTOR2I target( 2500000 + static_cast<int>( rng() % 6000000 ),
                                 8000000 + static_cast<int>( rng() % 8000000 ) );

                m_router->Move( target, nullptr );
                PNS::DIFF_PAIR trace = Trace();

                if( trace.CP().SegmentCount() == 0 )
                    continue;

                routed++;
                withArcs += trace.CP().ArcCount() > 0 ? 1 : 0;
                endsOnArc += trace.CP().IsArcSegment( trace.CP().SegmentCount() - 1 ) ? 1 : 0;
                leadInArcs += trace.CP().SegmentCount() > 1 && trace.CP().IsArcSegment( 1 )
                                      && trace.CN().SegmentCount() > 1 && trace.CN().IsArcSegment( 1 )
                                      ? 1
                                      : 0;

                GAP_RANGE gap = measureGap( trace.CP(), trace.CN() );

                BOOST_CHECK_EQUAL( countTinySegments( trace.CP() ) + countTinySegments( trace.CN() ), 0 );

                if( gap.m_min < GAP - GAP_TOLERANCE || gap.m_max > GAP + GAP_TOLERANCE )
                {
                    bad++;
                    BOOST_TEST_MESSAGE( "pad bad mode " << mode << " via " << via << " target " << target << " gap "
                                                        << gap.m_min << " - " << gap.m_max << " P "
                                                        << trace.CP().Format() << " N " << trace.CN().Format() );
                }
            }

            BOOST_TEST_MESSAGE( "pads mode " << mode << " via " << via << " routed " << routed << " with arcs "
                                             << withArcs << " bad " << bad << " ends on arc " << endsOnArc
                                             << " lead-in arcs " << leadInArcs );
            BOOST_CHECK_EQUAL( bad, 0 );
            BOOST_CHECK_EQUAL( endsOnArc, 0 );
            BOOST_CHECK_GT( withArcs, 0 );
            BOOST_CHECK_EQUAL( leadInArcs, routed );
            m_router->StopRouting();
        }
    }
}


BOOST_AUTO_TEST_CASE( NarrowPadPitchReachesTheCursor )
{
    auto addPad = [&]( const VECTOR2I& aPosition, int aNet )
    {
        FOOTPRINT* footprint = new FOOTPRINT( m_board.get() );
        footprint->SetPosition( aPosition );
        PAD* pad = new PAD( footprint );
        pad->SetShape( PADSTACK::ALL_LAYERS, PAD_SHAPE::RECTANGLE );
        pad->SetSize( PADSTACK::ALL_LAYERS, VECTOR2I( 150000, 600000 ) );
        pad->SetAttribute( PAD_ATTRIB::SMD );
        pad->SetLayerSet( LSET( { F_Cu } ) );
        pad->SetPosition( aPosition );
        pad->SetNetCode( aNet );
        footprint->Add( pad );
        m_board->Add( footprint );
        return pad;
    };

    PAD* padP = addPad( VECTOR2I( 250000, 20000000 ), 1 );
    addPad( VECTOR2I( 0, 20000000 ), 2 );

    for( DIRECTION_45::CORNER_MODE corner : { DIRECTION_45::ROUNDED_45, DIRECTION_45::ROUNDED_90 } )
    {
        for( PNS::PNS_MODE mode : MODES )
        {
            Start( corner, mode, padP );

            int routed = 0;
            int far = 0;

            for( int i = 1; i <= 40; i++ )
            {
                VECTOR2I target( -100000 * i, 20000000 - 200000 * i );

                m_router->Move( target, nullptr );
                PNS::DIFF_PAIR trace = Trace();

                if( trace.CP().SegmentCount() == 0 )
                    continue;

                routed++;

                VECTOR2I middle = ( trace.CP().CLastPoint() + trace.CN().CLastPoint() ) / 2;

                if( ( middle - target ).EuclideanNorm() > SPACING )
                    far++;
            }

            BOOST_TEST_MESSAGE( "narrow pitch corner " << corner << " mode " << mode << " routed " << routed
                                                       << " far from the cursor " << far );
            BOOST_CHECK_GT( routed, 20 );
            BOOST_CHECK_EQUAL( far, 0 );
            m_router->StopRouting();
        }
    }
}


BOOST_AUTO_TEST_CASE( FinishingOnAnotherRouteLeavesNoStubs )
{
    PCB_TRACK* startP = AddTrack( VECTOR2I( 6000000, -SPACING / 2 ), VECTOR2I( 8000000, -SPACING / 2 ), 1 );
    AddTrack( VECTOR2I( 6000000, SPACING / 2 ), VECTOR2I( 8000000, SPACING / 2 ), 2 );

    for( DIRECTION_45::CORNER_MODE corner : { DIRECTION_45::MITERED_45, DIRECTION_45::ROUNDED_45 } )
    {
        for( PNS::PNS_MODE mode : MODES )
        {
            BOOST_TEST_CONTEXT( "corner " << corner << " mode " << mode )
            {
                Start( corner, mode, startP );

                const VECTOR2I  end( -1000000, -SPACING / 2 );
                PNS::ITEM*      endItem = m_router->GetWorld()->FindItemByParent( m_tracks[0] );
                PNS::NET_HANDLE netP = m_board->FindNet( 1 );
                PNS::NET_HANDLE netN = m_board->FindNet( 2 );

                BOOST_REQUIRE( endItem );
                m_router->Move( end, endItem );
                BOOST_CHECK( m_router->FixRoute( end, endItem, true, false ) );

                PNS::NODE* world = m_router->GetWorld();
                int        looseP = countLooseEnds( world, netP );
                int        looseN = countLooseEnds( world, netN );

                BOOST_TEST_MESSAGE( "finish on route corner " << corner << " mode " << mode << " loose ends P "
                                                              << looseP << " N " << looseN );
                BOOST_CHECK_EQUAL( looseP, 2 );
                BOOST_CHECK_EQUAL( looseN, 2 );

                m_router->StopRouting();
            }
        }
    }
}


BOOST_AUTO_TEST_CASE( ViasDoNotCollide )
{
    auto addPad = [&]( const VECTOR2I& aPos, int aNet )
    {
        FOOTPRINT* footprint = new FOOTPRINT( m_board.get() );
        PAD*       pad = new PAD( footprint );

        footprint->SetPosition( aPos );
        pad->SetPosition( aPos );
        pad->SetShape( PADSTACK::ALL_LAYERS, PAD_SHAPE::RECTANGLE );
        pad->SetSize( PADSTACK::ALL_LAYERS, VECTOR2I( 800000, 300000 ) );
        pad->SetAttribute( PAD_ATTRIB::SMD );
        pad->SetLayerSet( LSET( { F_Cu } ) );
        pad->SetNetCode( aNet );
        footprint->Add( pad );
        m_board->Add( footprint );
        return pad;
    };

    PAD* padP = addPad( VECTOR2I( 0, 9750000 ), 1 );
    addPad( VECTOR2I( 0, 10250000 ), 2 );

    for( PNS::PNS_MODE mode : MODES )
    {
        int counts[2] = { 0, 0 };

        for( DIRECTION_45::CORNER_MODE corner : { DIRECTION_45::MITERED_45, DIRECTION_45::ROUNDED_45 } )
        {
            int& collisions = counts[corner == DIRECTION_45::ROUNDED_45 ? 1 : 0];

            Start( corner, mode, padP );
            m_router->ToggleViaPlacement();

            std::mt19937 rng( 3 );

            for( int i = 0; i < 100; i++ )
            {
                VECTOR2I target( 2500000 + static_cast<int>( rng() % 6000000 ),
                                 8000000 + static_cast<int>( rng() % 8000000 ) );

                m_router->Move( target, nullptr );

                PNS::NODE*           node = m_router->Placer()->CurrentNode( true );
                std::set<PNS::ITEM*> items;
                node->AllItemsInNet( m_board->FindNet( 1 ), items );
                node->AllItemsInNet( m_board->FindNet( 2 ), items );

                for( PNS::ITEM* item : items )
                    collisions += isRealCollision( node, item ) ? 1 : 0;
            }

            m_router->StopRouting();
        }

        BOOST_TEST_MESSAGE( "vias mode " << mode << " collisions mitred " << counts[0] << " rounded " << counts[1] );
        BOOST_CHECK_LE( counts[1], counts[0] );
    }
}


BOOST_AUTO_TEST_CASE( StraightViaHopDoesNotCollide )
{
    auto addPad = [&]( const VECTOR2I& aPos, int aNet )
    {
        FOOTPRINT* footprint = new FOOTPRINT( m_board.get() );
        PAD*       pad = new PAD( footprint );

        footprint->SetPosition( aPos );
        pad->SetPosition( aPos );
        pad->SetShape( PADSTACK::ALL_LAYERS, PAD_SHAPE::RECTANGLE );
        pad->SetSize( PADSTACK::ALL_LAYERS, VECTOR2I( 800000, 300000 ) );
        pad->SetAttribute( PAD_ATTRIB::SMD );
        pad->SetLayerSet( LSET( { F_Cu } ) );
        pad->SetNetCode( aNet );
        footprint->Add( pad );
        m_board->Add( footprint );
        return pad;
    };

    PAD* padP = addPad( VECTOR2I( 0, 9750000 ), 1 );
    addPad( VECTOR2I( 0, 10250000 ), 2 );

    for( PNS::PNS_MODE mode : MODES )
    {
        int counts[2] = { 0, 0 };
        int placed[2] = { 0, 0 };

        for( DIRECTION_45::CORNER_MODE corner : { DIRECTION_45::MITERED_45, DIRECTION_45::ROUNDED_45 } )
        {
            const int index = corner == DIRECTION_45::ROUNDED_45 ? 1 : 0;

            for( int x = 3000000; x < 20000000; x += 1100000 )
            {
                for( int y : { 9900000, 10000000, 10100000 } )
                {
                    BOOST_TEST_CONTEXT( "mode " << mode << " corner " << index << " x " << x << " y " << y )
                    {
                        Start( corner, mode, padP );

                        const VECTOR2I target( x, y );

                        m_router->Move( target - VECTOR2I( 1000000, 0 ), nullptr );
                        m_router->Move( target, nullptr );
                        m_router->ToggleViaPlacement();
                        m_router->Move( target + VECTOR2I( 1000, 0 ), nullptr );

                        if( Trace().CP().SegmentCount() == 0 )
                        {
                            m_router->StopRouting();
                            continue;
                        }

                        m_router->FixRoute( target + VECTOR2I( 1000, 0 ), nullptr, true, false );
                        m_router->CommitRouting();
                        m_router->StopRouting();

                        PNS::NODE*           world = m_router->GetWorld();
                        std::set<PNS::ITEM*> items;
                        world->AllItemsInNet( m_board->FindNet( 1 ), items );
                        world->AllItemsInNet( m_board->FindNet( 2 ), items );

                        for( PNS::ITEM* item : items )
                        {
                            placed[index] += item->OfKind( PNS::ITEM::VIA_T ) ? 1 : 0;
                            counts[index] += isRealCollision( world, item ) ? 1 : 0;
                        }
                    }
                }
            }
        }

        BOOST_TEST_MESSAGE( "via hop mode " << mode << " vias mitred " << placed[0] << " rounded " << placed[1]
                                            << " collisions mitred " << counts[0] << " rounded " << counts[1] );
        BOOST_CHECK_GT( placed[1], 0 );
        BOOST_CHECK_LE( counts[1], counts[0] );
    }
}


BOOST_AUTO_TEST_CASE( ShoveThroughLooseTracks )
{
    for( int x = 5000000; x <= 17000000; x += 3000000 )
        AddTrack( VECTOR2I( x, 1200000 ), VECTOR2I( x, 9000000 ), 3 );

    int reached[2] = { 0, 0 };
    int    collisions[2] = { 0, 0 };
    int    total = 0;
    double elapsed[2] = { 0.0, 0.0 };

    for( int y = 1000000; y <= 8000000; y += 250000 )
    {
        total++;

        for( DIRECTION_45::CORNER_MODE corner : { DIRECTION_45::MITERED_45, DIRECTION_45::ROUNDED_45 } )
        {
            const int index = corner == DIRECTION_45::ROUNDED_45 ? 1 : 0;

            BOOST_TEST_CONTEXT( "corner " << index << " y " << y )
            {
                Start( corner, PNS::RM_Shove );

                const VECTOR2I target( 20000000, y );

                const auto before = std::chrono::steady_clock::now();

                for( int step = 1; step <= 20; step++ )
                    m_router->Move( target * step / 20, nullptr );

                elapsed[index] += std::chrono::duration<double>( std::chrono::steady_clock::now() - before ).count();

                PNS::DIFF_PAIR trace = Trace();

                if( trace.CP().PointCount() > 0 && trace.CN().PointCount() > 0 )
                {
                    const VECTOR2I middle = ( trace.CP().CLastPoint() + trace.CN().CLastPoint() ) / 2;
                    reached[index] += ( middle - target ).EuclideanNorm() < 2 * SPACING ? 1 : 0;
                }

                PNS::NODE*           node = m_router->Placer()->CurrentNode( true );
                std::set<PNS::ITEM*> items;
                node->AllItemsInNet( m_board->FindNet( 1 ), items );
                node->AllItemsInNet( m_board->FindNet( 2 ), items );

                for( PNS::ITEM* item : items )
                    collisions[index] += isRealCollision( node, item ) ? 1 : 0;

                m_router->StopRouting();
            }
        }
    }

    BOOST_TEST_MESSAGE( "shove loose tracks: targets " << total << " reached mitred " << reached[0] << " rounded "
                                                       << reached[1] << " collisions mitred " << collisions[0]
                                                       << " rounded " << collisions[1] << " seconds per step mitred "
                                                       << elapsed[0] / ( 20 * total ) << " rounded "
                                                       << elapsed[1] / ( 20 * total ) );
    BOOST_CHECK_GE( reached[1], reached[0] );
    BOOST_CHECK_LE( collisions[1], collisions[0] );
}


BOOST_AUTO_TEST_CASE( RadiusRatio )
{
    const std::vector<double> ratios = { 0.0, 1.0, 3.0, 8.0, 20.0, 100.0 };

    for( PNS::PNS_MODE mode : MODES )
    {
        double previousLargest = 0.0;

        for( double ratio : ratios )
        {
            m_settings.SetDiffPairCornerRadiusRatio( ratio );
            Start( DIRECTION_45::ROUNDED_45, mode );

            std::mt19937 rng( 5 );
            int          bad = 0;
            int          missed = 0;
            double       largest = 0.0;

            for( int i = 0; i < 100; i++ )
            {
                VECTOR2I target( 1000000 + static_cast<int>( rng() % 25000000 ),
                                 static_cast<int>( rng() % 40000000 ) - 20000000 );

                m_router->Move( target, nullptr );
                PNS::DIFF_PAIR trace = Trace();
                GAP_RANGE      gap = measureGap( trace.CP(), trace.CN() );

                for( const SHAPE_LINE_CHAIN* lane : { &trace.CP(), &trace.CN() } )
                {
                    for( size_t arc = 0; arc < lane->ArcCount(); arc++ )
                        largest = std::max( largest, lane->Arc( arc ).GetRadius() );
                }

                VECTOR2I middle = ( trace.CP().CLastPoint() + trace.CN().CLastPoint() ) / 2;

                if( ( middle - target ).EuclideanNorm() > 2.0 * SPACING )
                {
                    missed++;
                    BOOST_TEST_MESSAGE( "radius missed mode " << mode << " ratio " << ratio << " target " << target
                                                              << " end " << middle );
                }

                if( gap.m_min < GAP - GAP_TOLERANCE || gap.m_max > GAP + GAP_TOLERANCE )
                {
                    bad++;
                    BOOST_TEST_MESSAGE( "radius bad mode " << mode << " ratio " << ratio << " target " << target
                                                           << " gap " << gap.m_min << " - " << gap.m_max << " P "
                                                           << trace.CP().Format() << " N " << trace.CN().Format() );
                }
            }

            BOOST_TEST_MESSAGE( "radius mode " << mode << " ratio " << ratio << " largest outer radius " << largest
                                               << " allowed " << ( ratio + 1.0 ) * SPACING << " bad " << bad << " missed "
                                               << missed );
            BOOST_CHECK_EQUAL( bad, 0 );
            BOOST_CHECK_LE( largest, ( ratio + 1.0 ) * SPACING + 100.0 );
            BOOST_CHECK_GE( largest, previousLargest - 100.0 );
            previousLargest = largest;
            m_router->StopRouting();
        }
    }
}


BOOST_AUTO_TEST_CASE( Rounded90Sweep )
{
    for( PNS::PNS_MODE mode : MODES )
    {
        Start( DIRECTION_45::ROUNDED_90, mode );

        std::mt19937 rng( 9 );
        int          bad = 0;
        int          quarterArcs = 0;
        int          eighthArcs = 0;
        int          wrongEnd = 0;

        for( int i = 0; i < 300; i++ )
        {
            VECTOR2I target( 2000000 + static_cast<int>( rng() % 12000000 ),
                             static_cast<int>( rng() % 24000000 ) - 12000000 );

            m_router->Move( target, nullptr );
            PNS::DIFF_PAIR trace = Trace();
            GAP_RANGE      gap = measureGap( trace.CP(), trace.CN() );

            for( size_t arc = 0; arc < trace.CP().ArcCount(); arc++ )
            {
                double angle = std::abs( trace.CP().Arc( arc ).GetCentralAngle().AsDegrees() );

                if( std::abs( angle - 90.0 ) < 1.0 )
                    quarterArcs++;
                else
                    eighthArcs++;
            }

            VECTOR2I middle = ( trace.CP().CLastPoint() + trace.CN().CLastPoint() ) / 2;

            if( ( middle - target ).EuclideanNorm() > SPACING )
                wrongEnd++;

            if( gap.m_min < GAP - GAP_TOLERANCE || gap.m_max > GAP + GAP_TOLERANCE )
            {
                bad++;
                BOOST_TEST_MESSAGE( "r90 bad mode " << mode << " target " << target << " gap " << gap.m_min << " - "
                                                    << gap.m_max << " P " << trace.CP().Format() << " N "
                                                    << trace.CN().Format() );
            }
        }

        BOOST_TEST_MESSAGE( "r90 mode " << mode << " bad " << bad << " quarter " << quarterArcs << " other "
                                        << eighthArcs << " end off " << wrongEnd );
        BOOST_CHECK_EQUAL( bad, 0 );
        BOOST_CHECK_GT( quarterArcs, 100 );
        m_router->StopRouting();
    }
}


BOOST_AUTO_TEST_CASE( StartFromArcEnd )
{
    for( PCB_TRACK* track : m_tracks )
    {
        m_board->Remove( track );
        delete track;
    }

    m_tracks.clear();

    for( int direction = 0; direction < 8; direction++ )
    {
        for( double sweep : { 45.0, -45.0, 90.0, -90.0 } )
        {
            BOOST_TEST_CONTEXT( "direction " << direction << " sweep " << sweep )
            {
                std::vector<PCB_ARC*> arcs;

                auto pointOnArc = []( double aRadius, double aDegrees )
                {
                    double angle = aDegrees * M_PI / 180.0;

                    return VECTOR2I( KiROUND( aRadius * std::cos( angle ) ), KiROUND( aRadius * std::sin( angle ) ) );
                };

                for( int net : { 1, 2 } )
                {
                    double   radius = 3000000.0 + ( net == 1 ? SPACING : 0 );
                    double   start = 45.0 * direction;
                    PCB_ARC* arc = new PCB_ARC( m_board.get() );

                    arc->SetStart( pointOnArc( radius, start ) );
                    arc->SetMid( pointOnArc( radius, start + sweep / 2.0 ) );
                    arc->SetEnd( pointOnArc( radius, start + sweep ) );
                    arc->SetWidth( WIDTH );
                    arc->SetLayer( F_Cu );
                    arc->SetNetCode( net );
                    m_board->Add( arc );
                    arcs.push_back( arc );

                    double   back = ( start + ( sweep > 0.0 ? -90.0 : 90.0 ) ) * M_PI / 180.0;
                    VECTOR2D stub( std::cos( back ) * 2000000.0, std::sin( back ) * 2000000.0 );

                    AddTrack( arc->GetStart() + VECTOR2I( KiROUND( stub.x ), KiROUND( stub.y ) ), arc->GetStart(),
                              net );
                }

                double   endAngle = ( 45.0 * direction + sweep + ( sweep > 0.0 ? 90.0 : -90.0 ) ) * M_PI / 180.0;
                VECTOR2D forward( std::cos( endAngle ), std::sin( endAngle ) );
                VECTOR2D sideways( -forward.y, forward.x );

                std::vector<PCB_TRACK*> stubs = m_tracks;

                m_tracks = { arcs[0], arcs[1] };
                Start( DIRECTION_45::ROUNDED_45, PNS::RM_MarkObstacles );

                for( double lateral : { 0.0, 3000000.0, -3000000.0 } )
                {
                    VECTOR2D middle = ( VECTOR2D( arcs[0]->GetEnd() ) + VECTOR2D( arcs[1]->GetEnd() ) ) / 2.0;
                    VECTOR2D aim = middle + forward * 8000000.0 + sideways * lateral;

                    m_router->Move( VECTOR2I( KiROUND( aim.x ), KiROUND( aim.y ) ), nullptr );
                    PNS::DIFF_PAIR trace = Trace();
                    BOOST_REQUIRE_GT( trace.CP().SegmentCount(), 0 );

                    GAP_RANGE gap = measureGap( trace.CP(), trace.CN() );
                    VECTOR2D  firstLeg( trace.CP().CPoint( 1 ) - trace.CP().CPoint( 0 ) );

                    BOOST_CHECK_GT( firstLeg.Dot( forward ) / firstLeg.EuclideanNorm(), 0.9999 );
                    BOOST_CHECK_SMALL( gap.m_min - GAP, GAP_TOLERANCE );
                    BOOST_CHECK_SMALL( gap.m_max - GAP, GAP_TOLERANCE );
                }

                m_router->StopRouting();
                m_router.reset();

                stubs.insert( stubs.end(), arcs.begin(), arcs.end() );

                for( PCB_TRACK* track : stubs )
                {
                    m_board->Remove( track );
                    delete track;
                }

                m_tracks.clear();
            }
        }
    }
}


BOOST_AUTO_TEST_CASE( ContinueFromTheEnd )
{
    const std::vector<VECTOR2I> second = { { 4000000, 0 },       { 0, 4000000 },      { 0, -4000000 },
                                           { 4000000, 4000000 }, { 4000000, -4000000 }, { 3000000, 1000000 } };

    int tiny = 0;
    int shortPieces = 0;
    int joins = 0;

    for( PNS::PNS_MODE mode : MODES )
    {
        for( const VECTOR2I& first : TARGETS )
        {
            for( const VECTOR2I& offset : second )
            {
                BOOST_TEST_CONTEXT( "mode " << mode << " first " << first << " offset " << offset )
                {
                    Start( DIRECTION_45::ROUNDED_45, mode );

                    m_router->Move( first, nullptr );
                    PNS::DIFF_PAIR trace = Trace();

                    if( trace.CP().SegmentCount() == 0 || !m_router->FixRoute( first, nullptr, true, false ) )
                    {
                        m_router->StopRouting();
                        continue;
                    }

                    m_router->CommitRouting();
                    m_router->StopRouting();

                    PNS::NODE*         world = m_router->GetWorld();
                    PNS::NET_HANDLE    netP = m_board->FindNet( 1 );
                    PNS::NET_HANDLE    netN = m_board->FindNet( 2 );
                    const VECTOR2I     endP = trace.CP().CLastPoint();
                    const PNS::JOINT*  joint = world->FindJoint( endP, 0, netP );

                    BOOST_REQUIRE( joint );
                    BOOST_REQUIRE( !joint->LinkList().empty() );

                    PNS::ITEM* endItem = joint->LinkList().front();

                    BOOST_REQUIRE_MESSAGE( m_router->StartRouting( endP, endItem, 0 ), m_router->FailureReason() );

                    const VECTOR2I target = first + offset;

                    m_router->Move( target, nullptr );

                    if( Trace().CP().SegmentCount() > 0 && m_router->FixRoute( target, nullptr, true, false ) )
                    {
                        m_router->CommitRouting();
                        joins++;
                    }

                    m_router->StopRouting();
                    world = m_router->GetWorld();

                    int tinyHere = countTinySegments( world, netP ) + countTinySegments( world, netN );
                    int shortHere = 0;

                    for( PNS::NET_HANDLE net : { netP, netN } )
                    {
                        std::set<PNS::ITEM*> items;
                        world->AllItemsInNet( net, items, PNS::ITEM::SEGMENT_T );

                        for( PNS::ITEM* item : items )
                        {
                            int length = static_cast<PNS::SEGMENT*>( item )->Seg().Length();
                            shortHere += length >= 10 && length < 5000 ? 1 : 0;
                        }
                    }

                    if( tinyHere + shortHere > 0 )
                    {
                        BOOST_TEST_MESSAGE( "continue mode " << mode << " first " << first << " offset " << offset
                                                             << " tiny " << tinyHere << " short " << shortHere );
                    }

                    if( static_cast<int64_t>( offset.y ) * first.y >= 0 )
                    {
                        GAP_RANGE gap = measureCommitted( world, netP, netN, 2.0 * SPACING );

                        BOOST_CHECK_SMALL( gap.m_min - GAP, GAP_TOLERANCE );
                        BOOST_CHECK_SMALL( gap.m_max - GAP, GAP_TOLERANCE );
                    }

                    tiny += tinyHere;
                    shortPieces += shortHere;
                }
            }
        }
    }

    BOOST_TEST_MESSAGE( "continue joins " << joins << " tiny " << tiny << " short " << shortPieces );
    BOOST_CHECK_GT( joins, 0 );
    BOOST_CHECK_EQUAL( tiny, 0 );
    BOOST_CHECK_EQUAL( shortPieces, 0 );
}


BOOST_AUTO_TEST_CASE( LeadInCornersAreRounded )
{
    const SHAPE_LINE_CHAIN p( { { 0, -250000 }, { 500000, -250000 }, { 600000, -SPACING / 2 }, { 10000000, -SPACING / 2 } } );
    const SHAPE_LINE_CHAIN n( { { 0, 250000 }, { 500000, 250000 }, { 600000, SPACING / 2 }, { 10000000, SPACING / 2 } } );

    PNS::DP_ROUNDING_PARAMS params;
    params.m_spacing = SPACING;
    params.m_tolerance = 1000;
    params.m_maxInnerRadius = 300000;

    PNS::DP_ROUNDING_RESULT rounded = PNS::RoundDiffPairCorners( p, n, params );

    BOOST_CHECK_EQUAL( rounded.m_roundedCorners, 0 );
    BOOST_CHECK_EQUAL( rounded.m_laneCorners, 4 );
    BOOST_REQUIRE_EQUAL( rounded.m_p.ArcCount(), 2 );
    BOOST_REQUIRE_EQUAL( rounded.m_n.ArcCount(), 2 );
    BOOST_CHECK_EQUAL( rounded.m_p.CPoint( 0 ), p.CPoint( 0 ) );
    BOOST_CHECK_EQUAL( rounded.m_n.CPoint( 0 ), n.CPoint( 0 ) );
    BOOST_CHECK_EQUAL( rounded.m_p.CLastPoint(), p.CLastPoint() );
    BOOST_CHECK_EQUAL( rounded.m_n.CLastPoint(), n.CLastPoint() );

    for( size_t i = 0; i < rounded.m_p.ArcCount(); i++ )
    {
        BOOST_CHECK_GT( rounded.m_p.Arc( i ).GetRadius(), 70000.0 );
        BOOST_CHECK_LE( rounded.m_p.Arc( i ).GetRadius(), 300000.0 + 100.0 );
    }

    std::vector<VECTOR2D> sampledP = sampleChain( rounded.m_p );
    std::vector<VECTOR2D> sampledN = sampleChain( rounded.m_n );
    double                closest = std::numeric_limits<double>::max();

    for( const VECTOR2D& point : sampledP )
    {
        double distance = distanceToPolyline( point, sampledN );
        closest = std::min( closest, distance );

        if( point.x > 1000000.0 )
            BOOST_CHECK_SMALL( distance - SPACING, GAP_TOLERANCE );
    }

    BOOST_CHECK_GE( closest, SPACING - GAP_TOLERANCE );

    const SHAPE_LINE_CHAIN turning( { { 0, 0 }, { 10000000, 0 }, { 20000000, 10000000 } } );
    const SHAPE_LINE_CHAIN inside( { { 9904329, 2230970 }, { 9904329, 230970 } } );
    const SHAPE_LINE_CHAIN shortInside( { { 9770388, 2554328 }, { 9770388, 554328 } } );

    PNS::DP_ROUNDING_RESULT blocked = PNS::RoundDiffPairCorners( turning, inside, params );
    BOOST_CHECK_EQUAL( blocked.m_p.ArcCount(), 0 );
    BOOST_CHECK_EQUAL( blocked.m_laneCorners, 0 );

    PNS::DP_ROUNDING_RESULT free = PNS::RoundDiffPairCorners( turning, shortInside, params );
    BOOST_CHECK_EQUAL( free.m_p.ArcCount(), 1 );
    BOOST_CHECK_EQUAL( free.m_laneCorners, 1 );
}


BOOST_AUTO_TEST_CASE( ShortStepsBecomeGentleCurves )
{
    constexpr int STEP = 100000;

    for( bool coupled : { false, true } )
    {
        const int        stepN = coupled ? STEP : 0;
        SHAPE_LINE_CHAIN p( { { 0, 0 }, { 3000000, 0 }, { 3000000 + STEP, STEP }, { 8000000, STEP } } );
        SHAPE_LINE_CHAIN n( { { 0, SPACING },
                              { 3000000 - ( coupled ? 124264 : 0 ), SPACING },
                              { 3000000 - ( coupled ? 124264 : 0 ) + stepN, SPACING + stepN },
                              { 8000000, SPACING + stepN } } );

        if( !coupled )
            n = SHAPE_LINE_CHAIN( { { 0, SPACING + STEP }, { 8000000, SPACING + STEP } } );

        PNS::DP_ROUNDING_PARAMS params;
        params.m_spacing = SPACING;
        params.m_tolerance = 1000;
        params.m_maxInnerRadius = 1000000;

        PNS::DP_ROUNDING_RESULT rounded = PNS::RoundDiffPairCorners( p, n, params );

        BOOST_TEST_CONTEXT( "coupled " << coupled )
        {
            BOOST_REQUIRE_EQUAL( rounded.m_p.ArcCount(), 2 );

            for( size_t i = 0; i < rounded.m_p.ArcCount(); i++ )
            {
                double radius = rounded.m_p.Arc( i ).GetRadius();
                double expected = 1000000.0 + ( coupled && i == 0 ? SPACING : 0.0 );

                BOOST_TEST_MESSAGE( "step arc " << i << " radius " << radius << " angle "
                                                << rounded.m_p.Arc( i ).GetCentralAngle().AsDegrees() );
                BOOST_CHECK_GT( radius, 0.99 * std::min( expected, 1000000.0 ) );
                BOOST_CHECK_LT( std::abs( rounded.m_p.Arc( i ).GetCentralAngle().AsDegrees() ), 44.0 );
            }

            BOOST_CHECK_EQUAL( rounded.m_p.CPoint( 0 ), p.CPoint( 0 ) );
            BOOST_CHECK_EQUAL( rounded.m_p.CLastPoint(), p.CLastPoint() );

            if( coupled )
            {
                BOOST_REQUIRE_EQUAL( rounded.m_n.ArcCount(), 2 );
                GAP_RANGE gap = measureGap( rounded.m_p, rounded.m_n );
                BOOST_TEST_MESSAGE( "step gap " << gap.m_min << " - " << gap.m_max );
                BOOST_CHECK_SMALL( gap.m_min - GAP, GAP_TOLERANCE );
                BOOST_CHECK_SMALL( gap.m_max - GAP, GAP_TOLERANCE );
            }
        }
    }
}


BOOST_AUTO_TEST_CASE( RestoreRoundsNewBendsWithTheSetting )
{
    const SHAPE_LINE_CHAIN p( { { 0, 0 }, { 6000000, 0 }, { 12000000, 6000000 }, { 20000000, 6000000 } } );
    const SHAPE_LINE_CHAIN n( { { 0, SPACING },
                                { 5875736, SPACING },
                                { 11875736, 6000000 + SPACING },
                                { 20000000, 6000000 + SPACING } } );

    PNS::DP_ROUNDING_PARAMS params;
    params.m_spacing = SPACING;
    params.m_tolerance = 1000;
    params.m_restore = true;

    PNS::DP_ROUNDING_RESULT sharp = PNS::RoundDiffPairCorners( p, n, params );
    BOOST_CHECK_EQUAL( sharp.m_p.ArcCount(), 0 );
    BOOST_CHECK_EQUAL( sharp.m_n.ArcCount(), 0 );

    params.m_maxInnerRadius = 600000;

    PNS::DP_ROUNDING_RESULT rounded = PNS::RoundDiffPairCorners( p, n, params );
    BOOST_CHECK_EQUAL( rounded.m_roundedCorners, 2 );
    BOOST_REQUIRE_EQUAL( rounded.m_p.ArcCount(), 2 );
    BOOST_REQUIRE_EQUAL( rounded.m_n.ArcCount(), 2 );

    const double innerP = std::min( rounded.m_p.Arc( 0 ).GetRadius(), rounded.m_n.Arc( 0 ).GetRadius() );
    BOOST_CHECK_SMALL( innerP - 600000.0, 10.0 );

    GAP_RANGE gap = measureGap( rounded.m_p, rounded.m_n );
    BOOST_CHECK_SMALL( gap.m_min - GAP, GAP_TOLERANCE );
    BOOST_CHECK_SMALL( gap.m_max - GAP, GAP_TOLERANCE );

    const SHAPE_LINE_CHAIN leadP( { { 0, -250000 }, { 500000, -250000 }, { 600000, -SPACING / 2 }, { 10000000, -SPACING / 2 } } );
    const SHAPE_LINE_CHAIN leadN( { { 0, 250000 }, { 500000, 250000 }, { 600000, SPACING / 2 }, { 10000000, SPACING / 2 } } );

    params.m_maxInnerRadius = 0;
    BOOST_CHECK_EQUAL( PNS::RoundDiffPairCorners( leadP, leadN, params ).m_laneCorners, 0 );

    params.m_maxInnerRadius = 300000;
    BOOST_CHECK_EQUAL( PNS::RoundDiffPairCorners( leadP, leadN, params ).m_laneCorners, 4 );
}


BOOST_AUTO_TEST_CASE( UnroundRestoresTheCorners )
{
    const SHAPE_LINE_CHAIN p( { { 0, 0 }, { 6000000, 0 }, { 12000000, 6000000 }, { 20000000, 6000000 } } );
    const SHAPE_LINE_CHAIN n( { { 0, SPACING },
                                { 5875736, SPACING },
                                { 11875736, 6000000 + SPACING },
                                { 20000000, 6000000 + SPACING } } );

    PNS::DP_ROUNDING_PARAMS params;
    params.m_spacing = SPACING;
    params.m_tolerance = 1000;

    for( int radius : { 0, 100000, 500000, 1200000, 5000000 } )
    {
        BOOST_TEST_CONTEXT( "radius " << radius )
        {
            params.m_maxInnerRadius = radius;
            params.m_restore = false;
            params.m_cornerRadii.clear();
            params.m_laneRadii.clear();

            PNS::DP_ROUNDING_RESULT first = PNS::RoundDiffPairCorners( p, n, params );
            SHAPE_LINE_CHAIN        sharpP = first.m_p;
            SHAPE_LINE_CHAIN        sharpN = first.m_n;

            BOOST_REQUIRE( PNS::UnroundDiffPairCorners( sharpP, sharpN, params ) );
            BOOST_REQUIRE_EQUAL( sharpP.PointCount(), p.PointCount() );
            BOOST_REQUIRE_EQUAL( sharpN.PointCount(), n.PointCount() );

            for( int i = 0; i < p.PointCount(); i++ )
            {
                BOOST_CHECK_LE( sharpP.CPoint( i ).Distance( p.CPoint( i ) ), 10 );
                BOOST_CHECK_LE( sharpN.CPoint( i ).Distance( n.CPoint( i ) ), 10 );
            }

            params.m_maxInnerRadius = 1;
            PNS::DP_ROUNDING_RESULT second = PNS::RoundDiffPairCorners( sharpP, sharpN, params );

            BOOST_REQUIRE_EQUAL( second.m_p.ArcCount(), first.m_p.ArcCount() );
            BOOST_REQUIRE_EQUAL( second.m_n.ArcCount(), first.m_n.ArcCount() );

            for( size_t i = 0; i < first.m_p.ArcCount(); i++ )
                BOOST_CHECK_SMALL( second.m_p.Arc( i ).GetRadius() - first.m_p.Arc( i ).GetRadius(), 100.0 );
        }
    }

    SHAPE_LINE_CHAIN mitredP( p );
    SHAPE_LINE_CHAIN mitredN( n );
    BOOST_CHECK( !PNS::UnroundDiffPairCorners( mitredP, mitredN, params ) );

    params.m_maxInnerRadius = 500000;
    params.m_restore = false;
    params.m_cornerRadii.clear();
    params.m_laneRadii.clear();
    SHAPE_LINE_CHAIN roundedP = PNS::RoundDiffPairCorners( p, n, params ).m_p;
    BOOST_CHECK( !PNS::UnroundDiffPairCorners( roundedP, mitredN, params ) );
    BOOST_CHECK_GT( roundedP.ArcCount(), 0 );
}


BOOST_AUTO_TEST_CASE( DragKeepsTheGap )
{
    ReplaceWithRoundedPair();
    m_settings.SetKeepDPCouplingWhenDragging( true );

    int drags = 0;

    for( PNS::PNS_MODE mode : MODES )
    {
        for( PCB_TRACK* track : m_tracks )
        {
            if( track->Type() != PCB_TRACE_T || track->GetLength() < 2000000 )
                continue;

            for( int distance : { 200000, 500000, 900000, -200000, -500000, -900000 } )
            {
                BOOST_TEST_CONTEXT( "mode " << mode << " from " << track->GetStart() << " net "
                                            << track->GetNetCode() << " distance " << distance )
                {
                    LoadRouter( mode );

                    VECTOR2I  middle = ( track->GetStart() + track->GetEnd() ) / 2;
                    VECTOR2I  along = track->GetEnd() - track->GetStart();
                    VECTOR2I  aside = VECTOR2I( -along.y, along.x ).Resize( std::abs( distance ) );
                    PNS::ITEM* item = m_router->GetWorld()->FindItemByParent( track );

                    BOOST_REQUIRE( m_router->StartDragging( middle, item, PNS::DM_ANY ) );
                    BOOST_CHECK( m_router->Move( distance > 0 ? middle + aside : middle - aside, nullptr ) );

                    PNS::NODE*      node = m_router->GetDragger()->CurrentNode();
                    PNS::NET_HANDLE netP = m_board->FindNet( 1 );
                    PNS::NET_HANDLE netN = m_board->FindNet( 2 );
                    GAP_RANGE       gap = measureCommitted( node, netP, netN, SPACING + 1000000.0, 1500000.0, 18500000.0 );

                    PNS::NODE::ITEM_VECTOR removed;
                    PNS::NODE::ITEM_VECTOR added;
                    std::set<BOARD_ITEM*>  removedParents;
                    std::set<BOARD_ITEM*>  keptParents;

                    node->GetUpdatedItems( removed, added );

                    for( PNS::ITEM* item : removed )
                    {
                        BOOST_CHECK( item->Parent() );
                        BOOST_CHECK( removedParents.insert( item->Parent() ).second );
                    }

                    for( PNS::NET_HANDLE net : { netP, netN } )
                    {
                        std::set<PNS::ITEM*> items;
                        node->AllItemsInNet( net, items, PNS::ITEM::SEGMENT_T | PNS::ITEM::ARC_T );

                        for( PNS::ITEM* item : items )
                        {
                            if( item->Parent() )
                                keptParents.insert( item->Parent() );
                        }
                    }

                    for( PCB_TRACK* original : m_tracks )
                        BOOST_CHECK_EQUAL( removedParents.count( original ) + keptParents.count( original ), 1u );

                    BOOST_CHECK_GT( removed.size(), 0u );
                    BOOST_CHECK_GT( added.size(), 0u );

                    BOOST_CHECK_EQUAL( countLooseEnds( node, netP ), 2 );
                    BOOST_CHECK_EQUAL( countLooseEnds( node, netN ), 2 );
                    BOOST_CHECK_EQUAL( countTinySegments( node, netP ) + countTinySegments( node, netN ), 0 );
                    BOOST_CHECK_GE( countArcs( node, netP ), 4 );
                    BOOST_CHECK_EQUAL( countArcs( node, netP ), countArcs( node, netN ) );
                    BOOST_CHECK_SMALL( gap.m_min - GAP, 30.0 );
                    BOOST_CHECK_SMALL( gap.m_max - GAP, 30.0 );

                    drags++;
                    m_router->StopRouting();
                }
            }
        }
    }

    BOOST_CHECK_EQUAL( drags, 3 * 6 * 6 );
}


BOOST_AUTO_TEST_CASE( DragKeepsLeadInArcs )
{
    for( PCB_TRACK* track : m_tracks )
    {
        m_board->Remove( track );
        delete track;
    }

    m_tracks.clear();

    BOARD_DESIGN_SETTINGS& bds = m_board->GetDesignSettings();
    bds.m_NetSettings->GetDefaultNetclass()->SetDiffPairGap( GAP );
    bds.m_DRCEngine->InitEngine( wxFileName() );

    const SHAPE_LINE_CHAIN p( { { -1000000, -1000000 }, { 0, 0 }, { 20000000, 0 }, { 21000000, -1000000 } } );
    const SHAPE_LINE_CHAIN n( { { -1000000, 1000000 + SPACING },
                                { 0, SPACING },
                                { 20000000, SPACING },
                                { 21000000, 1000000 + SPACING } } );

    PNS::DP_ROUNDING_PARAMS params;
    params.m_spacing = SPACING;
    params.m_tolerance = 1000;
    params.m_maxInnerRadius = 600000;

    PNS::DP_ROUNDING_RESULT rounded = PNS::RoundDiffPairCorners( p, n, params );
    BOOST_REQUIRE_EQUAL( rounded.m_roundedCorners, 0 );
    BOOST_REQUIRE_EQUAL( rounded.m_p.ArcCount(), 2 );

    AddChain( rounded.m_p, 1 );
    AddChain( rounded.m_n, 2 );

    m_settings.SetKeepDPCouplingWhenDragging( true );
    m_settings.SetDiffPairCornerRadiusRatio( 2.0 );

    PCB_TRACK* straight = nullptr;

    for( PCB_TRACK* track : m_tracks )
    {
        if( track->GetNetCode() == 1 && track->Type() == PCB_TRACE_T && track->GetLength() > 10000000 )
            straight = track;
    }

    BOOST_REQUIRE( straight );

    for( PNS::PNS_MODE mode : MODES )
    {
        BOOST_TEST_CONTEXT( "mode " << mode )
        {
            LoadRouter( mode );

            const VECTOR2I middle = ( straight->GetStart() + straight->GetEnd() ) / 2;
            PNS::ITEM*     item = m_router->GetWorld()->FindItemByParent( straight );

            BOOST_REQUIRE( m_router->StartDragging( middle, item, PNS::DM_ANY ) );
            BOOST_CHECK( m_router->Move( middle + VECTOR2I( 0, -2000000 ), nullptr ) );

            PNS::NODE*      node = m_router->GetDragger()->CurrentNode();
            PNS::NET_HANDLE netP = m_board->FindNet( 1 );
            PNS::NET_HANDLE netN = m_board->FindNet( 2 );

            BOOST_TEST_MESSAGE( "new bends mode " << mode << " arcs P " << countArcs( node, netP ) << " N "
                                                  << countArcs( node, netN ) );
            BOOST_CHECK_EQUAL( countArcs( node, netP ), 2 );
            BOOST_CHECK_EQUAL( countArcs( node, netN ), 2 );
            BOOST_CHECK_EQUAL( countLooseEnds( node, netP ), 2 );
            BOOST_CHECK_EQUAL( countLooseEnds( node, netN ), 2 );

            m_router->StopRouting();
        }
    }
}


BOOST_AUTO_TEST_CASE( DragAnArcOfAPair )
{
    ReplaceWithRoundedPair();
    m_settings.SetKeepDPCouplingWhenDragging( true );

    for( PNS::PNS_MODE mode : MODES )
    {
        for( PCB_TRACK* track : m_tracks )
        {
            if( track->Type() != PCB_ARC_T )
                continue;

            LoadRouter( mode );

            VECTOR2I   mid = static_cast<PCB_ARC*>( track )->GetMid();
            PNS::ITEM* item = m_router->GetWorld()->FindItemByParent( track );

            BOOST_REQUIRE( m_router->StartDragging( mid, item, PNS::DM_ANY ) );
            BOOST_CHECK_NO_THROW( m_router->Move( mid + VECTOR2I( 0, 100000 ), nullptr ) );
            BOOST_CHECK_NO_THROW( m_router->Move( mid - VECTOR2I( 0, 100000 ), nullptr ) );

            m_router->StopRouting();
        }
    }
}


BOOST_AUTO_TEST_CASE( TuningReportsTheRealLength )
{
    ReplaceWithRoundedPair();
    m_board->BuildConnectivity();

    int changed = 0;

    for( PNS::ROUTER_MODE mode : { PNS::PNS_MODE_TUNE_SINGLE, PNS::PNS_MODE_TUNE_DIFF_PAIR } )
    {
        for( int reach : { 1000000, 3000000, 8000000, 14000000, 19000000 } )
        {
            BOOST_TEST_CONTEXT( "mode " << mode << " reach " << reach )
            {
                LoadRouter( PNS::RM_MarkObstacles );
                m_router->SetMode( mode );

                PNS::ITEM* item = m_router->GetWorld()->FindItemByParent( m_tracks[1] );
                VECTOR2I   start( 500000, 0 );
                VECTOR2I   end( reach, std::clamp( reach - 6000000, 0, 6000000 ) );

                BOOST_REQUIRE_MESSAGE( m_router->StartRouting( start, item, 0 ), m_router->FailureReason() );

                auto*                 placer = static_cast<PNS::MEANDER_PLACER_BASE*>( m_router->Placer() );
                PNS::MEANDER_SETTINGS settings = placer->MeanderSettings();

                settings.m_netClass = m_tracks[1]->GetEffectiveNetClass();
                settings.SetTargetLength( 30000000LL );
                settings.m_minAmplitude = 200000;
                settings.m_maxAmplitude = 1000000;
                settings.m_spacing = 600000;
                placer->UpdateSettings( settings );

                const long long before = placer->TuningLengthResult();

                m_router->Move( end, nullptr );

                const long long reported = placer->TuningLengthResult();
                const PNS::ITEM_SET traces = placer->Traces();
                long long       actual = 0;

                for( int i = 0; i < traces.Size(); i++ )
                {
                    if( traces[i]->OfKind( PNS::ITEM::LINE_T ) )
                    {
                        auto* line = static_cast<PNS::LINE*>( traces[i] );
                        actual = std::max<long long>( actual, line->CLine().Length() );
                    }
                }

                BOOST_CHECK_LE( std::llabs( reported - actual ), 50 );
                changed += std::llabs( reported - before ) > 100000;
                m_router->StopRouting();
            }
        }
    }

    BOOST_CHECK_GE( changed, 4 );
}


BOOST_AUTO_TEST_CASE( SkewTuningReachesTheTarget )
{
    ReplaceWithRoundedPair();
    m_board->BuildConnectivity();

    for( int target : { 300000, 600000 } )
    {
        BOOST_TEST_CONTEXT( "target " << target )
        {
            LoadRouter( PNS::RM_MarkObstacles );
            m_router->SetMode( PNS::PNS_MODE_TUNE_DIFF_PAIR_SKEW );

            PNS::ITEM* item = m_router->GetWorld()->FindItemByParent( m_tracks[1] );
            VECTOR2I   start( 500000, 0 );

            BOOST_REQUIRE_MESSAGE( m_router->StartRouting( start, item, 0 ), m_router->FailureReason() );

            auto*                 placer = static_cast<PNS::MEANDER_PLACER_BASE*>( m_router->Placer() );
            PNS::MEANDER_SETTINGS settings = placer->MeanderSettings();

            settings.m_netClass = m_tracks[1]->GetEffectiveNetClass();
            MINOPTMAX<int> skew;
            skew.SetMin( target - 5000 );
            skew.SetOpt( target );
            skew.SetMax( target + 5000 );
            settings.SetTargetSkew( skew );
            placer->UpdateSettings( settings );

            const long long before = placer->TuningLengthResult();

            m_router->Move( VECTOR2I( 5500000, 0 ), nullptr );

            const long long after = placer->TuningLengthResult();

            BOOST_TEST_MESSAGE( "skew before " << before << " after " << after );
            BOOST_CHECK_LE( std::llabs( after - target ), 5000 );
            m_router->StopRouting();
        }
    }
}


BOOST_AUTO_TEST_SUITE_END()
