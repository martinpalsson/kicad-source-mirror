/*
 * KiRouter - a push-and-(sometimes-)shove PCB router
 *
 * Copyright The KiCad Developers, see AUTHORS.txt for contributors.
 *
 * This program is free software: you can redistribute it and/or modify it
 * under the terms of the GNU General Public License as published by the
 * Free Software Foundation, either version 3 of the License, or (at your
 * option) any later version.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#include "pns_diff_pair_rounding.h"
#include "pns_arc.h"
#include "pns_line.h"
#include "pns_node.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <vector>

#include <geometry/shape_arc.h>

namespace PNS {

namespace {

constexpr double MIN_TURN_SINE = 1e-3;
constexpr double MIN_TURN_COSINE = -0.01;
constexpr double PARALLEL_COSINE = 0.99999;
constexpr double ROUNDING_MARGIN = 2.0;
constexpr double MIN_ARC_RADIUS = 1000.0;
constexpr double MIN_INNER_RADIUS = 70000.0;
constexpr int    SNAP_DISTANCE = 10;
constexpr double MAX_VERTEX_ERROR = 200.0;
constexpr int    MAX_PASSES = 64;


struct CORNER
{
    VECTOR2D m_dirIn;
    VECTOR2D m_dirOut;
    double   m_cross = 0.0;
    double   m_tanHalf = 0.0;
    bool     m_acute = false;
};


enum class CORNER_LANES
{
    BOTH,
    ONLY_P,
    ONLY_N
};


struct CORNER_PAIR
{
    int          m_indexP = -1;
    int          m_indexN = -1;
    bool         m_outerIsP = false;
    double       m_tanHalf = 0.0;
    double       m_spacing = 0.0;
    double       m_innerRadius = 0.0;
    CORNER_LANES m_lanes = CORNER_LANES::BOTH;

    int Index( bool aIsP ) const { return aIsP ? m_indexP : m_indexN; }

    double SpacingOnLane( bool aIsP ) const
    {
        return m_lanes == CORNER_LANES::BOTH && m_outerIsP == aIsP ? m_spacing : 0.0;
    }
};


std::vector<CORNER> findCorners( const SHAPE_LINE_CHAIN& aChain )
{
    std::vector<CORNER> corners( aChain.PointCount() );

    for( int i = 1; i + 1 < aChain.PointCount(); i++ )
    {
        CORNER&  corner = corners[i];
        VECTOR2D in( aChain.CPoint( i ) - aChain.CPoint( i - 1 ) );
        VECTOR2D out( aChain.CPoint( i + 1 ) - aChain.CPoint( i ) );

        corner.m_dirIn = in / in.EuclideanNorm();
        corner.m_dirOut = out / out.EuclideanNorm();
        corner.m_cross = corner.m_dirIn.Cross( corner.m_dirOut );

        double cosine = corner.m_dirIn.Dot( corner.m_dirOut );

        corner.m_acute = cosine < MIN_TURN_COSINE;

        if( !corner.m_acute && std::abs( corner.m_cross ) >= MIN_TURN_SINE )
            corner.m_tanHalf = std::abs( corner.m_cross ) / ( 1.0 + cosine );
    }

    return corners;
}


std::vector<CORNER_PAIR> pairCorners( const SHAPE_LINE_CHAIN& aP, const std::vector<CORNER>& aCornersP,
                                      const SHAPE_LINE_CHAIN& aN, const std::vector<CORNER>& aCornersN,
                                      const DP_ROUNDING_PARAMS& aParams )
{
    std::vector<CORNER_PAIR> pairs;
    int                      firstN = 1;

    auto spacingMatches = [&aParams]( double aOffset )
    {
        return std::abs( std::abs( aOffset ) - aParams.m_spacing ) <= aParams.m_tolerance;
    };

    for( int i = 1; i + 1 < aP.PointCount(); i++ )
    {
        const CORNER& cornerP = aCornersP[i];

        if( cornerP.m_tanHalf == 0.0 )
            continue;

        for( int j = firstN; j + 1 < aN.PointCount(); j++ )
        {
            const CORNER& cornerN = aCornersN[j];

            if( cornerN.m_tanHalf == 0.0 || cornerP.m_cross * cornerN.m_cross <= 0.0 )
                continue;

            if( cornerP.m_dirIn.Dot( cornerN.m_dirIn ) < PARALLEL_COSINE
                || cornerP.m_dirOut.Dot( cornerN.m_dirOut ) < PARALLEL_COSINE )
            {
                continue;
            }

            VECTOR2D delta( aN.CPoint( j ) - aP.CPoint( i ) );
            double   offsetIn = cornerP.m_dirIn.Cross( delta );
            double   offsetOut = cornerP.m_dirOut.Cross( delta );

            if( offsetIn * offsetOut <= 0.0 || !spacingMatches( offsetIn ) || !spacingMatches( offsetOut ) )
                continue;

            CORNER_PAIR pair;
            pair.m_indexP = i;
            pair.m_indexN = j;
            pair.m_outerIsP = offsetIn * cornerP.m_cross > 0.0;
            pair.m_tanHalf = cornerP.m_tanHalf;
            pair.m_spacing = ( std::abs( offsetIn ) + std::abs( offsetOut ) ) / 2.0;
            pair.m_innerRadius = aParams.m_maxInnerRadius;
            pairs.push_back( pair );

            firstN = j + 1;
            break;
        }
    }

    return pairs;
}


bool limitRadii( const SHAPE_LINE_CHAIN& aChain, bool aIsP, const DP_ROUNDING_PARAMS& aParams,
                 std::vector<CORNER_PAIR>& aPairs, bool aOnlySingles )
{
    bool changed = false;

    for( int segment = 0; segment + 1 < aChain.PointCount(); segment++ )
    {
        std::vector<size_t> touching;
        double              fixedLength = 0.0;
        double              variableLength = 0.0;

        for( size_t i = 0; i < aPairs.size(); i++ )
        {
            const CORNER_PAIR& pair = aPairs[i];
            int                index = pair.Index( aIsP );

            if( index != segment && index != segment + 1 )
                continue;

            if( aOnlySingles && pair.m_lanes == CORNER_LANES::BOTH )
            {
                fixedLength += ( pair.SpacingOnLane( aIsP ) + pair.m_innerRadius ) * pair.m_tanHalf;
                continue;
            }

            touching.push_back( i );
            fixedLength += pair.SpacingOnLane( aIsP ) * pair.m_tanHalf;
            variableLength += pair.m_innerRadius * pair.m_tanHalf;
        }

        if( touching.empty() )
            continue;

        double length = VECTOR2D( aChain.CPoint( segment + 1 ) - aChain.CPoint( segment ) ).EuclideanNorm();
        double room = length - fixedLength - ROUNDING_MARGIN;

        if( segment + 2 == aChain.PointCount() )
            room = std::max( std::min( room, 0.0 ), room - aParams.m_minEndLength );

        if( room < -aParams.m_tolerance - ROUNDING_MARGIN )
        {
            aPairs.erase( aPairs.begin() + touching.back() );
            return true;
        }

        double available = std::max( room, 0.0 );

        if( variableLength > available + 0.5 )
        {
            for( size_t i : touching )
                aPairs[i].m_innerRadius *= available / variableLength;

            changed = true;
        }
    }

    return changed;
}


VECTOR2I pointAlong( const VECTOR2I& aOrigin, const VECTOR2D& aDirection, double aDistance )
{
    return aOrigin + VECTOR2I( KiROUND( aDirection.x * aDistance ), KiROUND( aDirection.y * aDistance ) );
}


SHAPE_LINE_CHAIN buildLane( const SHAPE_LINE_CHAIN& aChain, const std::vector<CORNER>& aCorners, bool aIsP,
                            const std::vector<CORNER_PAIR>& aPairs, int aWidth )
{
    SHAPE_LINE_CHAIN                lane;
    std::vector<const CORNER_PAIR*> onLane;
    size_t                          next = 0;

    for( const CORNER_PAIR& pair : aPairs )
    {
        if( pair.Index( aIsP ) >= 0 )
            onLane.push_back( &pair );
    }

    std::sort( onLane.begin(), onLane.end(),
               [aIsP]( const CORNER_PAIR* aA, const CORNER_PAIR* aB )
               {
                   return aA->Index( aIsP ) < aB->Index( aIsP );
               } );

    lane.SetWidth( aWidth );

    for( int i = 0; i < aChain.PointCount(); i++ )
    {
        const VECTOR2I& vertex = aChain.CPoint( i );

        if( next >= onLane.size() || onLane[next]->Index( aIsP ) != i )
        {
            lane.Append( vertex );
            continue;
        }

        const CORNER_PAIR& pair = *onLane[next++];
        double             radius = pair.m_innerRadius + pair.SpacingOnLane( aIsP );

        if( radius < MIN_ARC_RADIUS )
        {
            lane.Append( vertex );
            continue;
        }

        const CORNER& corner = aCorners[i];
        double        tangent = radius * pair.m_tanHalf;
        double        sagitta = radius * ( std::sqrt( 1.0 + pair.m_tanHalf * pair.m_tanHalf ) - 1.0 );
        VECTOR2D      bisector = corner.m_dirOut - corner.m_dirIn;

        bisector = bisector / bisector.EuclideanNorm();

        VECTOR2I start = pointAlong( vertex, corner.m_dirIn, -tangent );
        VECTOR2I end = pointAlong( vertex, corner.m_dirOut, tangent );

        if( lane.PointCount() && start.Distance( lane.CLastPoint() ) <= SNAP_DISTANCE )
            start = lane.CLastPoint();

        if( end.Distance( aChain.CPoint( i + 1 ) ) <= SNAP_DISTANCE )
            end = aChain.CPoint( i + 1 );

        lane.Append( SHAPE_ARC( start, pointAlong( vertex, bisector, sagitta ), end, aWidth ) );
    }

    return lane;
}


std::vector<CORNER_PAIR> laneCorners( const std::vector<CORNER>& aCorners, bool aIsP,
                                      const std::vector<CORNER_PAIR>& aPairs, const SHAPE_LINE_CHAIN& aChain,
                                      const DP_ROUNDING_PARAMS& aParams )
{
    std::vector<CORNER_PAIR> singles;

    for( int i = 1; i + 1 < static_cast<int>( aCorners.size() ); i++ )
    {
        if( aCorners[i].m_tanHalf == 0.0 )
            continue;

        bool paired = std::any_of( aPairs.begin(), aPairs.end(),
                                   [&]( const CORNER_PAIR& aPair )
                                   {
                                       return aPair.Index( aIsP ) == i;
                                   } );

        if( paired )
            continue;

        double radius = aParams.m_maxInnerRadius;

        if( aParams.m_restore )
        {
            radius = aParams.m_maxInnerRadius > 0 ? aParams.m_maxInnerRadius : -1.0;
            double reach = std::numeric_limits<double>::max();

            for( const DP_LANE_RADIUS& recorded : aParams.m_laneRadii )
            {
                double distance = static_cast<double>( aChain.CPoint( i ).SquaredDistance( recorded.m_vertex ) );

                if( recorded.m_isP == aIsP && distance < reach )
                {
                    reach = distance;
                    radius = recorded.m_radius;
                }
            }
        }

        if( radius < MIN_ARC_RADIUS )
            continue;

        CORNER_PAIR single;
        single.m_indexP = aIsP ? i : -1;
        single.m_indexN = aIsP ? -1 : i;
        single.m_tanHalf = aCorners[i].m_tanHalf;
        single.m_innerRadius = radius;
        single.m_lanes = aIsP ? CORNER_LANES::ONLY_P : CORNER_LANES::ONLY_N;
        singles.push_back( single );
    }

    return singles;
}


double distanceToLane( const SHAPE_ARC& aArc, const SHAPE_LINE_CHAIN& aLane )
{
    int64_t  best = std::numeric_limits<int64_t>::max();
    VECTOR2I ptA;
    VECTOR2I ptB;
    int64_t  distSq;

    for( int i = 0; i < aLane.SegmentCount(); i++ )
    {
        if( aLane.IsArcSegment( i ) )
            continue;

        if( aArc.NearestPoints( aLane.CSegment( i ), ptA, ptB, distSq ) )
            best = std::min( best, distSq );
    }

    for( const SHAPE_ARC& arc : aLane.CArcs() )
    {
        if( aArc.NearestPoints( arc, ptA, ptB, distSq ) )
            best = std::min( best, distSq );
    }

    return std::sqrt( static_cast<double>( best ) );
}


double distanceBetweenLanes( const SHAPE_LINE_CHAIN& aA, const SHAPE_LINE_CHAIN& aB )
{
    double best = std::numeric_limits<double>::max();

    for( int i = 0; i < aA.SegmentCount(); i++ )
    {
        for( int j = 0; j < aB.SegmentCount(); j++ )
            best = std::min( best, static_cast<double>( aA.CSegment( i ).Distance( aB.CSegment( j ) ) ) );
    }

    return best;
}


struct JOG
{
    int      m_index = -1;
    VECTOR2D m_dir;
    double   m_offset = 0.0;
    double   m_along = 0.0;
};


std::vector<JOG> findJogs( const SHAPE_LINE_CHAIN& aChain )
{
    std::vector<JOG> jogs;

    for( int i = 1; i + 2 < aChain.PointCount(); i++ )
    {
        VECTOR2D     dirA( aChain.CPoint( i ) - aChain.CPoint( i - 1 ) );
        VECTOR2D     dirC( aChain.CPoint( i + 2 ) - aChain.CPoint( i + 1 ) );
        const double lengthA = dirA.EuclideanNorm();
        const double lengthC = dirC.EuclideanNorm();

        if( lengthA <= 0.0 || lengthC <= 0.0 )
            continue;

        dirA = dirA / lengthA;
        dirC = dirC / lengthC;

        if( dirA.Dot( dirC ) < PARALLEL_COSINE )
            continue;

        const VECTOR2D step( aChain.CPoint( i + 1 ) - aChain.CPoint( i ) );
        JOG            jog;

        jog.m_index = i;
        jog.m_dir = dirA;
        jog.m_offset = dirA.Cross( step );
        jog.m_along = dirA.Dot( step );

        if( std::abs( jog.m_offset ) >= MIN_ARC_RADIUS && jog.m_along > 0.0 )
            jogs.push_back( jog );
    }

    return jogs;
}


double jogAngle( const JOG& aJog, double aRadiusSum )
{
    const double cosine = 1.0 - std::abs( aJog.m_offset ) / aRadiusSum;

    if( cosine <= 0.0 )
        return 0.0;

    const double theta = std::acos( cosine );

    return theta < std::atan2( std::abs( aJog.m_offset ), aJog.m_along ) ? theta : 0.0;
}


VECTOR2D jogDirection( const JOG& aJog, double aTheta )
{
    VECTOR2D side( -aJog.m_dir.y, aJog.m_dir.x );

    if( aJog.m_offset < 0.0 )
        side = side * -1.0;

    return aJog.m_dir * std::cos( aTheta ) + side * std::sin( aTheta );
}


std::optional<std::pair<VECTOR2D, VECTOR2D>> placeJog( const SHAPE_LINE_CHAIN& aChain, const JOG& aJog,
                                                       const VECTOR2D& aThrough, const VECTOR2D& aDirection,
                                                       double aMargin )
{
    const int      i = aJog.m_index;
    const VECTOR2D a0( aChain.CPoint( i - 1 ) );
    const VECTOR2D a1( aChain.CPoint( i ) );
    const VECTOR2D c0( aChain.CPoint( i + 1 ) );
    const VECTOR2D c1( aChain.CPoint( i + 2 ) );
    const double   denominator = aJog.m_dir.Cross( aDirection );

    if( std::abs( denominator ) < MIN_TURN_SINE )
        return std::nullopt;

    const double   toA = ( a1 - aThrough ).Cross( aJog.m_dir ) / -denominator;
    const double   toC = ( c0 - aThrough ).Cross( aJog.m_dir ) / -denominator;
    const VECTOR2D first = aThrough + aDirection * toA;
    const VECTOR2D second = aThrough + aDirection * toC;

    if( ( first - a0 ).Dot( aJog.m_dir ) < aMargin || ( c1 - second ).Dot( aJog.m_dir ) < aMargin )
        return std::nullopt;

    return std::make_pair( first, second );
}


void applyJog( SHAPE_LINE_CHAIN& aChain, const JOG& aJog, const std::pair<VECTOR2D, VECTOR2D>& aPoints )
{
    aChain.SetPoint( aJog.m_index, VECTOR2I( KiROUND( aPoints.first.x ), KiROUND( aPoints.first.y ) ) );
    aChain.SetPoint( aJog.m_index + 1, VECTOR2I( KiROUND( aPoints.second.x ), KiROUND( aPoints.second.y ) ) );
}


bool stepIsCoupled( const SHAPE_LINE_CHAIN& aChain, const JOG& aJog, const SHAPE_LINE_CHAIN& aOther,
                    const DP_ROUNDING_PARAMS& aParams )
{
    const SEG    step( aChain.CPoint( aJog.m_index ), aChain.CPoint( aJog.m_index + 1 ) );
    VECTOR2D     dir( step.B - step.A );
    const double length = dir.EuclideanNorm();

    dir = dir / length;

    for( int i = 0; i < aOther.SegmentCount(); i++ )
    {
        const SEG other = aOther.CSegment( i );
        VECTOR2D  otherDir( other.B - other.A );

        if( otherDir.EuclideanNorm() <= 0.0 )
            continue;

        otherDir = otherDir / otherDir.EuclideanNorm();

        if( std::abs( dir.Dot( otherDir ) ) < PARALLEL_COSINE )
            continue;

        const double lateral = dir.Cross( VECTOR2D( other.A - step.A ) );
        const double from = dir.Dot( VECTOR2D( other.A - step.A ) );
        const double to = dir.Dot( VECTOR2D( other.B - step.A ) );

        if( std::abs( std::abs( lateral ) - aParams.m_spacing ) <= aParams.m_tolerance
            && std::max( from, to ) > 0.0 && std::min( from, to ) < length )
        {
            return true;
        }
    }

    return false;
}


void smoothJogs( SHAPE_LINE_CHAIN& aP, SHAPE_LINE_CHAIN& aN, const DP_ROUNDING_PARAMS& aParams )
{
    if( aParams.m_maxInnerRadius < MIN_INNER_RADIUS )
        return;

    const double     radius = aParams.m_maxInnerRadius;
    const double     margin = aParams.m_tolerance + ROUNDING_MARGIN;
    std::vector<JOG> jogsP = findJogs( aP );
    std::vector<JOG> jogsN = findJogs( aN );
    std::vector<int> pairedN;
    std::set<int>    touchedP;
    std::set<int>    touchedN;

    auto overlaps = []( const JOG& aJog, const std::set<int>& aTouched )
    {
        for( int k = aJog.m_index - 1; k <= aJog.m_index + 2; k++ )
        {
            if( aTouched.count( k ) )
                return true;
        }

        return false;
    };

    auto touch = []( const JOG& aJog, std::set<int>& aTouched )
    {
        aTouched.insert( aJog.m_index );
        aTouched.insert( aJog.m_index + 1 );
    };

    auto applyIfNotCloser = [&]( SHAPE_LINE_CHAIN& aChain, const JOG& aJog,
                                 const std::pair<VECTOR2D, VECTOR2D>& aPoints, const SHAPE_LINE_CHAIN& aOther,
                                 std::set<int>& aTouched )
    {
        SHAPE_LINE_CHAIN smoothed( aChain );
        const double     before = std::min( distanceBetweenLanes( aChain, aOther ),
                                            static_cast<double>( aParams.m_spacing ) );

        applyJog( smoothed, aJog, aPoints );

        if( distanceBetweenLanes( smoothed, aOther ) >= before - SNAP_DISTANCE )
        {
            aChain = smoothed;
            touch( aJog, aTouched );
        }
    };

    auto middleOf = []( const SHAPE_LINE_CHAIN& aChain, const JOG& aJog )
    {
        return ( VECTOR2D( aChain.CPoint( aJog.m_index ) ) + VECTOR2D( aChain.CPoint( aJog.m_index + 1 ) ) ) / 2.0;
    };

    for( const JOG& jogP : jogsP )
    {
        const JOG* match = nullptr;

        for( const JOG& jogN : jogsN )
        {
            const double lateral = jogP.m_dir.Cross( VECTOR2D( aN.CPoint( jogN.m_index ) - aP.CPoint( jogP.m_index ) ) );

            if( jogP.m_dir.Dot( jogN.m_dir ) >= PARALLEL_COSINE
                && std::abs( jogP.m_offset - jogN.m_offset ) <= aParams.m_tolerance
                && std::abs( std::abs( lateral ) - aParams.m_spacing ) <= aParams.m_tolerance )
            {
                match = &jogN;
                break;
            }
        }

        if( overlaps( jogP, touchedP ) || ( match && overlaps( *match, touchedN ) ) )
            continue;

        if( match )
        {
            pairedN.push_back( match->m_index );

            const double theta = jogAngle( jogP, 2.0 * radius + aParams.m_spacing );

            if( theta <= 0.0 )
                continue;

            const VECTOR2D direction = jogDirection( jogP, theta );
            const VECTOR2D throughP = middleOf( aP, jogP );
            const double   lateral = jogP.m_dir.Cross( VECTOR2D( aN.CPoint( match->m_index )
                                                                 - aP.CPoint( jogP.m_index ) ) );
            const VECTOR2D normal( -direction.y, direction.x );
            const VECTOR2D throughN = throughP + normal * lateral;

            auto placedP = placeJog( aP, jogP, throughP, direction, margin );
            auto placedN = placeJog( aN, *match, throughN, direction, margin );

            if( placedP && placedN )
            {
                applyJog( aP, jogP, *placedP );
                applyJog( aN, *match, *placedN );
                touch( jogP, touchedP );
                touch( *match, touchedN );
            }

            continue;
        }

        const double theta = jogAngle( jogP, 2.0 * radius );

        if( theta <= 0.0 || stepIsCoupled( aP, jogP, aN, aParams ) )
            continue;

        if( auto placed = placeJog( aP, jogP, middleOf( aP, jogP ), jogDirection( jogP, theta ), margin ) )
            applyIfNotCloser( aP, jogP, *placed, aN, touchedP );
    }

    for( const JOG& jogN : jogsN )
    {
        if( std::find( pairedN.begin(), pairedN.end(), jogN.m_index ) != pairedN.end()
            || overlaps( jogN, touchedN ) )
        {
            continue;
        }

        const double theta = jogAngle( jogN, 2.0 * radius );

        if( theta <= 0.0 || stepIsCoupled( aN, jogN, aP, aParams ) )
            continue;

        if( auto placed = placeJog( aN, jogN, middleOf( aN, jogN ), jogDirection( jogN, theta ), margin ) )
            applyIfNotCloser( aN, jogN, *placed, aP, touchedN );
    }
}


struct LANE_ARC
{
    VECTOR2I m_vertex;
    double   m_radius;
};


SHAPE_LINE_CHAIN unroundLane( const SHAPE_LINE_CHAIN& aChain, std::vector<LANE_ARC>& aArcs )
{
    SHAPE_LINE_CHAIN lane;
    const int        segments = aChain.SegmentCount();
    bool             afterArc = false;

    lane.SetWidth( aChain.Width() );

    for( int i = 0; i < segments; )
    {
        if( !aChain.IsArcSegment( i ) )
        {
            if( !afterArc )
                lane.Append( aChain.CPoint( i ) );

            afterArc = false;
            i++;
            continue;
        }

        const ssize_t arcIndex = aChain.ArcIndex( i );
        const int     first = i;

        while( i < segments && aChain.IsArcSegment( i ) && aChain.ArcIndex( i ) == arcIndex )
            i++;

        const SHAPE_ARC& arc = aChain.Arc( arcIndex );
        const VECTOR2D   center = arc.GetCenter();
        const VECTOR2D   middle = VECTOR2D( arc.GetArcMid() ) - center;
        const double     halfAngle = std::abs( arc.GetCentralAngle().AsRadians() ) / 2.0;
        const double     radius = arc.GetRadius();

        if( first == 0 )
            lane.Append( aChain.CPoint( 0 ) );

        VECTOR2D vertex = center + middle * ( radius / std::cos( halfAngle ) / middle.EuclideanNorm() );
        VECTOR2I rounded( KiROUND( vertex.x ), KiROUND( vertex.y ) );

        if( first > 0 && i < segments && !aChain.IsArcSegment( first - 1 ) && !aChain.IsArcSegment( i ) )
        {
            OPT_VECTOR2I crossing = aChain.CSegment( first - 1 ).IntersectLines( aChain.CSegment( i ) );

            if( crossing && crossing->Distance( rounded ) < MAX_VERTEX_ERROR )
                rounded = *crossing;
        }

        lane.Append( rounded );
        aArcs.push_back( { rounded, radius } );
        afterArc = true;

        if( i == segments )
            lane.Append( aChain.CLastPoint() );
    }

    if( !afterArc )
        lane.Append( aChain.CLastPoint() );

    return lane;
}

}


DP_ROUNDING_RESULT RoundDiffPairCorners( const SHAPE_LINE_CHAIN& aP, const SHAPE_LINE_CHAIN& aN,
                                         const DP_ROUNDING_PARAMS& aParams )
{
    DP_ROUNDING_RESULT result;

    result.m_p = aP;
    result.m_n = aN;

    if( aP.ArcCount() > 0 || aN.ArcCount() > 0 )
        return result;

    SHAPE_LINE_CHAIN p( aP );
    SHAPE_LINE_CHAIN n( aN );

    p.Simplify2();
    n.Simplify2();

    if( aParams.m_smoothJogs )
        smoothJogs( p, n, aParams );

    std::vector<CORNER>      cornersP = findCorners( p );
    std::vector<CORNER>      cornersN = findCorners( n );
    std::vector<CORNER_PAIR> pairs = pairCorners( p, cornersP, n, cornersN, aParams );
    std::vector<CORNER_PAIR> singlesP = laneCorners( cornersP, true, pairs, p, aParams );
    std::vector<CORNER_PAIR> singlesN = laneCorners( cornersN, false, pairs, n, aParams );

    if( aParams.m_restore && aParams.m_cornerRadii.empty() && aParams.m_maxInnerRadius <= 0 )
        pairs.clear();

    if( !aParams.m_cornerRadii.empty() )
    {
        for( CORNER_PAIR& pair : pairs )
        {
            const VECTOR2I& vertex = p.CPoint( pair.m_indexP );

            auto nearest = std::min_element( aParams.m_cornerRadii.begin(), aParams.m_cornerRadii.end(),
                                             [&vertex]( const DP_CORNER_RADIUS& aA, const DP_CORNER_RADIUS& aB )
                                             {
                                                 return vertex.SquaredDistance( aA.m_vertexP )
                                                        < vertex.SquaredDistance( aB.m_vertexP );
                                             } );

            pair.m_innerRadius = nearest->m_innerRadius;
        }

        std::erase_if( pairs,
                       []( const CORNER_PAIR& aPair )
                       {
                           return aPair.m_innerRadius < 0.0;
                       } );
    }

    const size_t foundPairs = pairs.size();

    auto limitAll = [&]( bool aOnlySingles )
    {
        for( int pass = 0; pass < MAX_PASSES; pass++ )
        {
            bool changedP = limitRadii( p, true, aParams, pairs, aOnlySingles );
            bool changedN = limitRadii( n, false, aParams, pairs, aOnlySingles );

            if( !changedP && !changedN )
                break;
        }

        for( CORNER_PAIR& pair : pairs )
        {
            if( pair.m_innerRadius < MIN_INNER_RADIUS )
                pair.m_innerRadius = 0.0;
        }
    };

    limitAll( false );

    pairs.insert( pairs.end(), singlesP.begin(), singlesP.end() );
    pairs.insert( pairs.end(), singlesN.begin(), singlesN.end() );

    limitAll( true );

    auto isBoth = []( const CORNER_PAIR& aPair )
    {
        return aPair.m_lanes == CORNER_LANES::BOTH;
    };

    const double clearance = std::min( distanceBetweenLanes( p, n ), static_cast<double>( aParams.m_spacing ) )
                             - aParams.m_tolerance;

    result.m_p = buildLane( p, cornersP, true, pairs, aP.Width() );
    result.m_n = buildLane( n, cornersN, false, pairs, aN.Width() );

    for( int pass = 0; pass < MAX_PASSES; pass++ )
    {
        auto tooClose = [&]( const SHAPE_LINE_CHAIN& aChain, const SHAPE_LINE_CHAIN& aLane,
                             const SHAPE_LINE_CHAIN& aOther, bool aIsP )
        {
            std::vector<size_t> found;

            for( const SHAPE_ARC& arc : aLane.CArcs() )
            {
                if( distanceToLane( arc, aOther ) >= clearance )
                    continue;

                size_t      nearest = pairs.size();
                SEG::ecoord nearestDistance = std::numeric_limits<SEG::ecoord>::max();

                for( size_t k = 0; k < pairs.size(); k++ )
                {
                    int index = pairs[k].Index( aIsP );

                    if( index < 0 )
                        continue;

                    SEG::ecoord distance = aChain.CPoint( index ).SquaredDistance( arc.GetArcMid() );

                    if( distance < nearestDistance )
                    {
                        nearest = k;
                        nearestDistance = distance;
                    }
                }

                if( nearest < pairs.size() && !isBoth( pairs[nearest] ) )
                    found.push_back( nearest );
            }

            return found;
        };

        std::vector<size_t> drop = tooClose( p, result.m_p, result.m_n, true );
        std::vector<size_t> dropN = tooClose( n, result.m_n, result.m_p, false );

        drop.insert( drop.end(), dropN.begin(), dropN.end() );

        if( drop.empty() )
            break;

        std::sort( drop.begin(), drop.end() );
        drop.erase( std::unique( drop.begin(), drop.end() ), drop.end() );

        for( auto it = drop.rbegin(); it != drop.rend(); ++it )
            pairs.erase( pairs.begin() + *it );

        result.m_p = buildLane( p, cornersP, true, pairs, aP.Width() );
        result.m_n = buildLane( n, cornersN, false, pairs, aN.Width() );
    }

    const size_t bothCount = static_cast<size_t>( std::count_if( pairs.begin(), pairs.end(), isBoth ) );

    result.m_roundedCorners = static_cast<int>( bothCount );
    result.m_droppedCorners = static_cast<int>( foundPairs - bothCount );
    result.m_laneCorners = static_cast<int>( std::count_if( pairs.begin(), pairs.end(),
                                                            [&]( const CORNER_PAIR& aPair )
                                                            {
                                                                return !isBoth( aPair )
                                                                       && aPair.m_innerRadius > 0.0;
                                                            } ) );

    auto isAcute = []( const CORNER& aCorner )
    {
        return aCorner.m_acute;
    };

    result.m_acuteCorners = static_cast<int>( std::count_if( cornersP.begin(), cornersP.end(), isAcute )
                                              + std::count_if( cornersN.begin(), cornersN.end(), isAcute ) );

    return result;
}


bool UnroundDiffPairCorners( SHAPE_LINE_CHAIN& aP, SHAPE_LINE_CHAIN& aN, DP_ROUNDING_PARAMS& aParams )
{
    if( aP.ArcCount() == 0 && aN.ArcCount() == 0 )
        return false;

    auto hasWideArc = []( const SHAPE_LINE_CHAIN& aChain )
    {
        return std::any_of( aChain.CArcs().begin(), aChain.CArcs().end(),
                            []( const SHAPE_ARC& aArc )
                            {
                                return std::abs( aArc.GetCentralAngle().AsDegrees() ) > 91.0;
                            } );
    };

    if( hasWideArc( aP ) || hasWideArc( aN ) )
        return false;

    std::vector<LANE_ARC> arcsP;
    std::vector<LANE_ARC> arcsN;
    SHAPE_LINE_CHAIN      p = unroundLane( aP, arcsP );
    SHAPE_LINE_CHAIN      n = unroundLane( aN, arcsN );
    bool                  reversed = false;

    if( p.PointCount() > 1 && n.PointCount() > 1 )
    {
        SEG::ecoord sameWay = p.CPoint( 0 ).SquaredDistance( n.CPoint( 0 ) )
                              + p.CLastPoint().SquaredDistance( n.CLastPoint() );
        SEG::ecoord oppositeWay = p.CPoint( 0 ).SquaredDistance( n.CLastPoint() )
                                  + p.CLastPoint().SquaredDistance( n.CPoint( 0 ) );

        reversed = oppositeWay < sameWay;

        if( reversed )
            n = n.Reverse();
    }

    p.Simplify2();
    n.Simplify2();

    std::vector<CORNER>           cornersP = findCorners( p );
    std::vector<CORNER>           cornersN = findCorners( n );
    std::vector<CORNER_PAIR>      pairs = pairCorners( p, cornersP, n, cornersN, aParams );
    std::vector<DP_CORNER_RADIUS> radii;
    std::vector<bool>             usedP( arcsP.size(), false );
    std::vector<bool>             usedN( arcsN.size(), false );

    auto radiusAt = []( const std::vector<LANE_ARC>& aArcs, const VECTOR2I& aVertex, std::vector<bool>& aUsed )
    {
        for( size_t k = 0; k < aArcs.size(); k++ )
        {
            if( !aUsed[k] && aArcs[k].m_vertex == aVertex )
            {
                aUsed[k] = true;
                return aArcs[k].m_radius;
            }
        }

        return 0.0;
    };

    for( const CORNER_PAIR& pair : pairs )
    {
        double radiusP = radiusAt( arcsP, p.CPoint( pair.m_indexP ), usedP );
        double radiusN = radiusAt( arcsN, n.CPoint( pair.m_indexN ), usedN );
        double inner = pair.m_outerIsP ? radiusN : radiusP;
        double outer = pair.m_outerIsP ? radiusP : radiusN;

        if( outer == 0.0 && inner == 0.0 )
            inner = -1.0;
        else if( std::abs( outer - inner - pair.m_spacing ) > aParams.m_tolerance )
            return false;

        radii.push_back( { p.CPoint( pair.m_indexP ), inner } );
    }

    std::vector<DP_LANE_RADIUS> laneRadii;

    for( size_t k = 0; k < arcsP.size(); k++ )
    {
        if( !usedP[k] )
            laneRadii.push_back( { arcsP[k].m_vertex, arcsP[k].m_radius, true } );
    }

    for( size_t k = 0; k < arcsN.size(); k++ )
    {
        if( !usedN[k] )
            laneRadii.push_back( { arcsN[k].m_vertex, arcsN[k].m_radius, false } );
    }

    aP = p;
    aN = reversed ? n.Reverse() : n;
    aParams.m_restore = true;
    aParams.m_cornerRadii = std::move( radii );
    aParams.m_laneRadii = std::move( laneRadii );

    return true;
}


static std::optional<int> findSlidableJog( const SHAPE_LINE_CHAIN& aChain )
{
    auto dir = [&]( int aIndex )
    {
        VECTOR2D d( aChain.CPoint( aIndex + 1 ) - aChain.CPoint( aIndex ) );
        return d / d.EuclideanNorm();
    };

    auto isAxis = []( const VECTOR2D& aDir )
    {
        return std::abs( aDir.x * aDir.y ) < MIN_TURN_SINE;
    };

    for( int k = 2; k + 2 < aChain.PointCount(); k++ )
    {
        VECTOR2D before = dir( k - 2 );
        VECTOR2D in = dir( k - 1 );
        VECTOR2D step = dir( k );
        VECTOR2D out = dir( k + 1 );

        if( isAxis( before ) && isAxis( in ) && !isAxis( step ) && in.Dot( out ) > 1.0 - MIN_TURN_SINE
            && std::abs( before.Dot( in ) ) < MIN_TURN_SINE )
        {
            return k;
        }
    }

    return std::nullopt;
}


static bool slideJogs( SHAPE_LINE_CHAIN& aP, SHAPE_LINE_CHAIN& aN, double aSpacing )
{
    std::optional<int> jogP = findSlidableJog( aP );
    std::optional<int> jogN = findSlidableJog( aN );

    if( !jogP || !jogN )
        return false;

    const int k = *jogP;
    const int m = *jogN;

    VECTOR2D in( aP.CPoint( k ) - aP.CPoint( k - 1 ) );
    VECTOR2D inN( aN.CPoint( m ) - aN.CPoint( m - 1 ) );
    VECTOR2D before( aP.CPoint( k - 1 ) - aP.CPoint( k - 2 ) );
    VECTOR2D beforeN( aN.CPoint( m - 1 ) - aN.CPoint( m - 2 ) );

    in = in / in.EuclideanNorm();
    inN = inN / inN.EuclideanNorm();
    before = before / before.EuclideanNorm();
    beforeN = beforeN / beforeN.EuclideanNorm();

    if( in.Dot( inN ) < 1.0 - MIN_TURN_SINE || before.Dot( beforeN ) < 1.0 - MIN_TURN_SINE )
        return false;

    VECTOR2D side( -in.y, in.x );
    double   shiftP = VECTOR2D( aP.CPoint( k + 1 ) - aP.CPoint( k ) ).Dot( side );
    double   shiftN = VECTOR2D( aN.CPoint( m + 1 ) - aN.CPoint( m ) ).Dot( side );

    if( std::abs( shiftP - shiftN ) > aSpacing / 2.0 )
        return false;

    VECTOR2D shift = side * ( ( shiftP + shiftN ) / 2.0 );
    VECTOR2D cornerP = VECTOR2D( aP.CPoint( k - 1 ) ) + shift;
    VECTOR2D cornerN = VECTOR2D( aN.CPoint( m - 1 ) ) + shift;

    if( ( cornerP - VECTOR2D( aP.CPoint( k - 2 ) ) ).Dot( before ) < aSpacing
        || ( cornerN - VECTOR2D( aN.CPoint( m - 2 ) ) ).Dot( before ) < aSpacing )
    {
        return false;
    }

    VECTOR2D endP = cornerP + in * ( VECTOR2D( aP.CPoint( k + 1 ) ) - cornerP ).Dot( in );
    VECTOR2D endN = cornerN + in * ( VECTOR2D( aN.CPoint( m + 1 ) ) - cornerN ).Dot( in );

    if( ( endP - cornerP ).Dot( in ) <= 0.0 || ( endN - cornerN ).Dot( in ) <= 0.0
        || ( VECTOR2D( aP.CPoint( k + 2 ) ) - endP ).Dot( in ) <= 0.0
        || ( VECTOR2D( aN.CPoint( m + 2 ) ) - endN ).Dot( in ) <= 0.0 )
    {
        return false;
    }

    auto round = []( const VECTOR2D& aPoint )
    {
        return VECTOR2I( KiROUND( aPoint.x ), KiROUND( aPoint.y ) );
    };

    aP.SetPoint( k - 1, round( cornerP ) );
    aP.SetPoint( k, round( endP ) );
    aP.Remove( k + 1 );
    aN.SetPoint( m - 1, round( cornerN ) );
    aN.SetPoint( m, round( endN ) );
    aN.Remove( m + 1 );
    aP.Simplify2();
    aN.Simplify2();

    return true;
}


static std::vector<int> findAxisToDiagonal( const SHAPE_LINE_CHAIN& aChain )
{
    std::vector<int> found;

    for( int k = 1; k + 1 < aChain.PointCount(); k++ )
    {
        VECTOR2D in( aChain.CPoint( k ) - aChain.CPoint( k - 1 ) );
        VECTOR2D step( aChain.CPoint( k + 1 ) - aChain.CPoint( k ) );

        in = in / in.EuclideanNorm();
        step = step / step.EuclideanNorm();

        if( std::abs( in.x * in.y ) < MIN_TURN_SINE && std::abs( step.x * step.y ) >= MIN_TURN_SINE )
            found.push_back( k );
    }

    return found;
}


static bool squareLaneJogAt( SHAPE_LINE_CHAIN& aP, SHAPE_LINE_CHAIN& aN, int k, int m, double aSpacing,
                             bool aFreeEnd )
{
    auto unit = []( const VECTOR2I& aFrom, const VECTOR2I& aTo )
    {
        VECTOR2D d( aTo - aFrom );
        return d / d.EuclideanNorm();
    };

    auto round = []( const VECTOR2D& aPoint )
    {
        return VECTOR2I( KiROUND( aPoint.x ), KiROUND( aPoint.y ) );
    };

    auto cornerAt = []( const VECTOR2D& aA, const VECTOR2D& aDirA, const VECTOR2D& aB, const VECTOR2D& aDirB )
    {
        return aA + aDirA * ( ( aB - aA ).Cross( aDirB ) / aDirA.Cross( aDirB ) );
    };

    const VECTOR2D in = unit( aP.CPoint( k - 1 ), aP.CPoint( k ) );

    if( in.Dot( unit( aN.CPoint( m - 1 ), aN.CPoint( m ) ) ) < 1.0 - MIN_TURN_SINE
        || unit( aP.CPoint( k ), aP.CPoint( k + 1 ) ).Dot( unit( aN.CPoint( m ), aN.CPoint( m + 1 ) ) )
                   < 1.0 - MIN_TURN_SINE )
    {
        return false;
    }

    const VECTOR2D a0( aP.CPoint( k ) );
    const VECTOR2D a1( aP.CPoint( k + 1 ) );
    const VECTOR2D b0( aN.CPoint( m ) );
    const VECTOR2D b1( aN.CPoint( m + 1 ) );
    VECTOR2D       side( -in.y, in.x );

    SHAPE_LINE_CHAIN p;
    SHAPE_LINE_CHAIN n;

    for( int q = 0; q < k; q++ )
        p.Append( aP.CPoint( q ) );

    for( int q = 0; q < m; q++ )
        n.Append( aN.CPoint( q ) );

    const bool lastP = k + 2 == aP.PointCount();
    const bool lastN = m + 2 == aN.PointCount();

    if( !lastP && !lastN )
    {
        const VECTOR2D out = unit( aP.CPoint( k + 1 ), aP.CPoint( k + 2 ) );

        if( in.Dot( out ) < 1.0 - MIN_TURN_SINE
            || in.Dot( unit( aN.CPoint( m + 1 ), aN.CPoint( m + 2 ) ) ) < 1.0 - MIN_TURN_SINE )
        {
            return false;
        }

        const double shiftP = ( a1 - a0 ).Dot( side );
        const double shiftN = ( b1 - b0 ).Dot( side );
        const double shift = ( shiftP + shiftN ) / 2.0;

        if( shiftP * shiftN <= 0.0 || std::abs( shift ) < 2.0 * aSpacing
            || std::abs( shiftP - shiftN ) > aSpacing / 2.0 )
        {
            return false;
        }

        const double   aside = ( b0 - a0 ).Dot( in ) > 0.0 ? aSpacing / 2.0 : -aSpacing / 2.0;
        const VECTOR2D middle = ( a0 + a1 + b0 + b1 ) / 4.0;
        const VECTOR2D p0 = a0 + in * ( middle - in * aside - a0 ).Dot( in );
        const VECTOR2D n0 = b0 + in * ( middle + in * aside - b0 ).Dot( in );
        const VECTOR2D p1 = p0 + side * shift;
        const VECTOR2D n1 = n0 + side * shift;
        const VECTOR2D p2 = p1 + in * ( a1 - p1 ).Dot( in );
        const VECTOR2D n2 = n1 + in * ( b1 - n1 ).Dot( in );

        if( ( p0 - VECTOR2D( aP.CPoint( k - 1 ) ) ).Dot( in ) < aSpacing
            || ( n0 - VECTOR2D( aN.CPoint( m - 1 ) ) ).Dot( in ) < aSpacing
            || ( p2 - p1 ).Dot( in ) < 0.0 || ( n2 - n1 ).Dot( in ) < 0.0
            || ( VECTOR2D( aP.CPoint( k + 2 ) ) - p2 ).Dot( in ) <= 0.0
            || ( VECTOR2D( aN.CPoint( m + 2 ) ) - n2 ).Dot( in ) <= 0.0 )
        {
            return false;
        }

        p.Append( round( p0 ) );
        p.Append( round( p1 ) );
        p.Append( round( p2 ) );
        n.Append( round( n0 ) );
        n.Append( round( n1 ) );
        n.Append( round( n2 ) );

        for( int q = k + 2; q < aP.PointCount(); q++ )
            p.Append( aP.CPoint( q ) );

        for( int q = m + 2; q < aN.PointCount(); q++ )
            n.Append( aN.CPoint( q ) );
    }
    else if( aFreeEnd && lastP && lastN )
    {
        const VECTOR2D middle = ( a1 + b1 ) / 2.0;
        const VECTOR2D center = ( a0 + b0 ) / 2.0;
        const double   offset = ( middle - center ).Dot( side );

        if( std::abs( offset ) < 2.0 * aSpacing )
            return false;

        const double handed = ( a0 - b0 ).Dot( side ) > 0.0 ? 1.0 : -1.0;

        if( offset < 0.0 )
            side = -side;

        const VECTOR2D left( -side.y, side.x );
        const VECTOR2D endP = middle + left * ( handed * aSpacing / 2.0 );
        const VECTOR2D endN = middle - left * ( handed * aSpacing / 2.0 );
        const VECTOR2D cornerP = cornerAt( a0, in, endP, side );
        const VECTOR2D cornerN = cornerAt( b0, in, endN, side );

        if( ( cornerP - VECTOR2D( aP.CPoint( k - 1 ) ) ).Dot( in ) <= 0.0
            || ( cornerN - VECTOR2D( aN.CPoint( m - 1 ) ) ).Dot( in ) <= 0.0
            || ( endP - cornerP ).Dot( side ) <= 0.0 || ( endN - cornerN ).Dot( side ) <= 0.0 )
        {
            return false;
        }

        p.Append( round( cornerP ) );
        p.Append( round( endP ) );
        n.Append( round( cornerN ) );
        n.Append( round( endN ) );
    }
    else
    {
        return false;
    }

    p.Simplify2();
    n.Simplify2();
    aP = p;
    aN = n;

    return true;
}


static bool squareLaneJogs( SHAPE_LINE_CHAIN& aP, SHAPE_LINE_CHAIN& aN, double aSpacing, bool aFreeEnd )
{
    std::vector<int> jogsP = findAxisToDiagonal( aP );
    std::vector<int> jogsN = findAxisToDiagonal( aN );

    if( jogsP.size() != jogsN.size() )
        return false;

    for( size_t idx = 0; idx < jogsP.size(); idx++ )
    {
        if( squareLaneJogAt( aP, aN, jogsP[idx], jogsN[idx], aSpacing, aFreeEnd ) )
            return true;
    }

    return false;
}


void SquareDiffPairCorners( SHAPE_LINE_CHAIN& aP, SHAPE_LINE_CHAIN& aN, const DP_ROUNDING_PARAMS& aParams,
                            bool aFreeEnd )
{
    if( aP.ArcCount() > 0 || aN.ArcCount() > 0 )
        return;

    SHAPE_LINE_CHAIN p( aP );
    SHAPE_LINE_CHAIN n( aN );

    p.Simplify2();
    n.Simplify2();


    const double spacing = aParams.m_spacing;

    auto isAxis = []( const VECTOR2D& aDir )
    {
        return std::abs( aDir.x * aDir.y ) < MIN_TURN_SINE;
    };

    auto round = []( const VECTOR2D& aPoint )
    {
        return VECTOR2I( KiROUND( aPoint.x ), KiROUND( aPoint.y ) );
    };

    auto cornerAt = []( const VECTOR2D& aA, const VECTOR2D& aDirA, const VECTOR2D& aB, const VECTOR2D& aDirB )
    {
        return aA + aDirA * ( ( aB - aA ).Cross( aDirB ) / aDirA.Cross( aDirB ) );
    };

    for( int pass = 0; pass < MAX_PASSES; pass++ )
    {
        std::vector<CORNER>      cornersP = findCorners( p );
        std::vector<CORNER>      cornersN = findCorners( n );
        std::vector<CORNER_PAIR> pairs = pairCorners( p, cornersP, n, cornersN, aParams );
        bool                     changed = slideJogs( p, n, spacing );

        for( size_t k = 0; k < pairs.size() && !changed; k++ )
        {
            const CORNER_PAIR& first = pairs[k];
            const int          i = first.m_indexP;
            const int          j = first.m_indexN;
            const VECTOR2D     in = cornersP[i].m_dirIn;
            const VECTOR2D     a0( p.CPoint( i ) );
            const VECTOR2D     b0( n.CPoint( j ) );

            if( !isAxis( in ) || isAxis( cornersP[i].m_dirOut ) )
                continue;

            auto room = [&]( const SHAPE_LINE_CHAIN& aChain, int aIndex, const VECTOR2D& aPoint,
                             const VECTOR2D& aDir )
            {
                return ( aPoint - VECTOR2D( aChain.CPoint( aIndex ) ) ).Dot( aDir );
            };

            bool hasSecond = k + 1 < pairs.size() && pairs[k + 1].m_indexP == i + 1
                             && pairs[k + 1].m_indexN == j + 1 && isAxis( cornersP[i + 1].m_dirOut );

            if( hasSecond )
            {
                const VECTOR2D out = cornersP[i + 1].m_dirOut;
                const VECTOR2D a1( p.CPoint( i + 1 ) );
                const VECTOR2D b1( n.CPoint( j + 1 ) );

                if( std::abs( in.Dot( out ) ) < MIN_TURN_SINE )
                {
                    p.Replace( i, i + 1, round( cornerAt( a0, in, a1, out ) ) );
                    n.Replace( j, j + 1, round( cornerAt( b0, in, b1, out ) ) );
                    changed = true;
                    continue;
                }

                VECTOR2D side = VECTOR2D( -in.y, in.x );
                double   offset = ( a1 - a0 ).Dot( side );

                if( in.Dot( out ) < 0.0 || std::abs( offset ) < 2.0 * spacing )
                    continue;

                if( offset < 0.0 )
                    side = -side;

                double   aside = ( b0 - a0 ).Dot( in ) > 0.0 ? spacing / 2.0 : -spacing / 2.0;
                VECTOR2D middle = ( a0 + a1 + b0 + b1 ) / 4.0;
                VECTOR2D legP = middle - in * aside;
                VECTOR2D legN = middle + in * aside;
                VECTOR2D p0 = cornerAt( a0, in, legP, side );
                VECTOR2D p1 = cornerAt( a1, in, legP, side );
                VECTOR2D n0 = cornerAt( b0, in, legN, side );
                VECTOR2D n1 = cornerAt( b1, in, legN, side );

                if( room( p, i - 1, p0, in ) < spacing || room( n, j - 1, n0, in ) < spacing
                    || -room( p, i + 2, p1, in ) < spacing || -room( n, j + 2, n1, in ) < spacing )
                {
                    continue;
                }

                p.SetPoint( i, round( p0 ) );
                p.SetPoint( i + 1, round( p1 ) );
                n.SetPoint( j, round( n0 ) );
                n.SetPoint( j + 1, round( n1 ) );
                changed = true;
                continue;
            }

            if( aFreeEnd && i + 2 == p.PointCount() && j + 2 == n.PointCount() )
            {
                VECTOR2D middle = ( VECTOR2D( p.CLastPoint() ) + VECTOR2D( n.CLastPoint() ) ) / 2.0;
                VECTOR2D side = VECTOR2D( -in.y, in.x );
                VECTOR2D center = ( a0 + b0 ) / 2.0;
                double   offset = ( middle - center ).Dot( side );

                if( std::abs( offset ) < 2.0 * spacing )
                    continue;

                double handed = ( a0 - b0 ).Dot( side ) > 0.0 ? 1.0 : -1.0;

                if( offset < 0.0 )
                    side = -side;

                VECTOR2D left = VECTOR2D( -side.y, side.x );
                VECTOR2D endP = middle + left * ( handed * spacing / 2.0 );
                VECTOR2D endN = middle - left * ( handed * spacing / 2.0 );

                p.SetPoint( i, round( cornerAt( a0, in, endP, side ) ) );
                p.SetPoint( i + 1, round( endP ) );
                n.SetPoint( j, round( cornerAt( b0, in, endN, side ) ) );
                n.SetPoint( j + 1, round( endN ) );
                changed = true;
            }
        }

        if( !changed )
            changed = squareLaneJogs( p, n, spacing, aFreeEnd );

        if( getenv( "DP_DBG" ) )
        {
            fprintf( stderr, "TMPDBG pass %d free %d changed %d pairs", pass, aFreeEnd ? 1 : 0, changed ? 1 : 0 );
            for( const CORNER_PAIR& cp : pairs ) fprintf( stderr, " %d/%d", cp.m_indexP, cp.m_indexN );
            fprintf( stderr, "\n  P" );
            for( int q = 0; q < p.PointCount(); q++ ) fprintf( stderr, " %d,%d", p.CPoint( q ).x, p.CPoint( q ).y );
            fprintf( stderr, "\n  N" );
            for( int q = 0; q < n.PointCount(); q++ ) fprintf( stderr, " %d,%d", n.CPoint( q ).x, n.CPoint( q ).y );
            fprintf( stderr, "\n" );
        }

        if( !changed )
            break;
    }

    aP = p;
    aN = n;
}


bool RespaceNarrowEnds( SHAPE_LINE_CHAIN& aP, SHAPE_LINE_CHAIN& aN, int aSpacing, int aTolerance )
{
    if( aP.ArcCount() > 0 || aN.ArcCount() > 0 )
        return false;

    SHAPE_LINE_CHAIN p( aP );
    SHAPE_LINE_CHAIN n( aN );

    p.Simplify2();
    n.Simplify2();

    const int segsP = p.SegmentCount();
    const int segsN = n.SegmentCount();

    if( segsP < 2 || segsN < 2 )
        return false;

    const double spacing = aSpacing;
    const double startGap = ( p.CPoint( 0 ) - n.CPoint( 0 ) ).EuclideanNorm();
    const double endGap = ( p.CLastPoint() - n.CLastPoint() ).EuclideanNorm();
    const bool   narrowStart = startGap < spacing - aTolerance;
    const bool   narrowEnd = endGap < spacing - aTolerance;

    if( !narrowStart && !narrowEnd )
        return false;

    bool pinched = false;

    for( int i = 1; i + 1 < segsP && !pinched; i++ )
    {
        for( int j = 1; j + 1 < segsN && !pinched; j++ )
        {
            if( p.CSegment( i ).Distance( n.CSegment( j ) ) < spacing - aTolerance )
                pinched = true;
        }
    }

    if( !pinched )
        return false;

    auto unit = []( const VECTOR2I& aFrom, const VECTOR2I& aTo )
    {
        VECTOR2D d( aTo - aFrom );
        return d / d.EuclideanNorm();
    };

    auto round = []( const VECTOR2D& aPoint )
    {
        return VECTOR2I( KiROUND( aPoint.x ), KiROUND( aPoint.y ) );
    };

    const VECTOR2D first = unit( p.CPoint( 0 ), p.CPoint( 1 ) );
    const VECTOR2D last = unit( p.CPoint( -2 ), p.CPoint( -1 ) );
    const VECTOR2D startOffset( n.CPoint( 0 ) - p.CPoint( 0 ) );
    const VECTOR2D endOffset( n.CLastPoint() - p.CLastPoint() );
    const double   side = startOffset.Cross( first ) < 0.0 ? 1.0 : -1.0;

    if( std::abs( startOffset.Dot( first ) ) > spacing / 4.0 || std::abs( endOffset.Dot( last ) ) > spacing / 4.0
        || ( endOffset.Cross( last ) < 0.0 ? 1.0 : -1.0 ) != side )
    {
        return false;
    }

    std::vector<VECTOR2D> dirs;
    std::vector<VECTOR2D> bases;

    for( int i = 0; i < segsP; i++ )
    {
        VECTOR2D dir = unit( p.CPoint( i ), p.CPoint( i + 1 ) );

        if( i > 0 && dir.Dot( dirs.back() ) < MIN_TURN_COSINE )
            return false;

        dirs.push_back( dir );
        bases.push_back( VECTOR2D( p.CPoint( i ) ) + VECTOR2D( -dir.y, dir.x ) * ( side * spacing ) );
    }

    std::vector<VECTOR2D> offset;
    offset.push_back( bases[0] );

    for( int i = 1; i < segsP; i++ )
    {
        const VECTOR2D& a = bases[i - 1];
        const VECTOR2D& b = bases[i];
        const double    cross = dirs[i - 1].Cross( dirs[i] );

        if( std::abs( cross ) < MIN_TURN_SINE )
            offset.push_back( b );
        else
            offset.push_back( a + dirs[i - 1] * ( ( b - a ).Cross( dirs[i] ) / cross ) );
    }

    offset.push_back( VECTOR2D( p.CLastPoint() ) + VECTOR2D( -last.y, last.x ) * ( side * spacing ) );

    SHAPE_LINE_CHAIN result;

    if( narrowStart )
    {
        const double room = ( offset[1] - offset[0] ).Dot( first );
        const double taper = std::min( room / 2.0, 20.0 * ( spacing - startGap ) );

        if( taper <= 0.0 )
            return false;

        result.Append( n.CPoint( 0 ) );
        result.Append( round( offset[0] + first * taper ) );
    }
    else
    {
        result.Append( n.CPoint( 0 ) );
    }

    for( size_t i = 1; i + 1 < offset.size(); i++ )
        result.Append( round( offset[i] ) );

    if( narrowEnd )
    {
        const double room = ( offset.back() - offset[offset.size() - 2] ).Dot( last );
        const double taper = std::min( room / 2.0, 20.0 * ( spacing - endGap ) );

        if( taper <= 0.0 )
            return false;

        result.Append( round( offset.back() - last * taper ) );
        result.Append( n.CLastPoint() );
    }
    else
    {
        result.Append( round( offset.back() ) );
    }

    result.Simplify2();
    aP = p;
    aN = result;

    return true;
}


bool LineCollidesWithArcs( NODE* aNode, const LINE& aLine, const COLLISION_SEARCH_OPTIONS& aOpts )
{
    if( aNode->CheckColliding( &aLine, aOpts ) )
        return true;

    for( size_t i = 0; i < aLine.CLine().ArcCount(); i++ )
    {
        ARC arc( aLine, aLine.CLine().Arc( i ) );

        if( aNode->CheckColliding( &arc, aOpts ) )
            return true;
    }

    return false;
}

}
