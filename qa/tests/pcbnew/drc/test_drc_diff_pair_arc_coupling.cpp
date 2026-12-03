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
#include <qa_utils/file_utils.h>
#include <pcbnew_utils/board_test_utils.h>

#include <board.h>
#include <board_design_settings.h>
#include <drc/drc_engine.h>
#include <drc/drc_item.h>
#include <netinfo.h>
#include <pcb_track.h>
#include <settings/settings_manager.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>


namespace
{

constexpr int WIDTH = 150000;
constexpr int GAP = 150000;


struct BEND
{
    double m_radiusP = 0.0;
    double m_radiusN = 0.0;
    double m_startP = 0.0;
    double m_startN = 0.0;
    double m_sweepP = 0.0;
    double m_sweepN = 0.0;
    bool   m_reverseP = false;
    bool   m_reverseN = false;
};


struct RESULT
{
    int m_gapErrors = 0;
    int m_uncoupledErrors = 0;
};


struct DRC_ARC_COUPLING_FIXTURE
{
    static VECTOR2I PointOnArc( double aRadius, double aDegrees )
    {
        double angle = aDegrees * M_PI / 180.0;

        return VECTOR2I( 50000000 + KiROUND( aRadius * std::cos( angle ) ),
                         50000000 + KiROUND( aRadius * std::sin( angle ) ) );
    }

    static void AddArc( BOARD& aBoard, double aRadius, double aStart, double aSweep, bool aReverse, int aNet )
    {
        PCB_ARC* arc = new PCB_ARC( &aBoard );
        VECTOR2I start = PointOnArc( aRadius, aStart );
        VECTOR2I end = PointOnArc( aRadius, aStart + aSweep );

        if( aReverse )
            std::swap( start, end );

        arc->SetStart( start );
        arc->SetMid( PointOnArc( aRadius, aStart + aSweep / 2.0 ) );
        arc->SetEnd( end );
        arc->SetWidth( WIDTH );
        arc->SetLayer( F_Cu );
        arc->SetNetCode( aNet );
        aBoard.Add( arc );
    }

    RESULT Run( const BEND& aBend, const std::string& aMaxUncoupled )
    {
        std::unique_ptr<BOARD> board = std::make_unique<BOARD>();
        BOARD_DESIGN_SETTINGS& bds = board->GetDesignSettings();

        board->Add( new NETINFO_ITEM( board.get(), wxT( "/D+" ), 1 ) );
        board->Add( new NETINFO_ITEM( board.get(), wxT( "/D-" ), 2 ) );

        AddArc( *board, aBend.m_radiusP, aBend.m_startP, aBend.m_sweepP, aBend.m_reverseP, 1 );
        AddArc( *board, aBend.m_radiusN, aBend.m_startN, aBend.m_sweepN, aBend.m_reverseN, 2 );
        board->BuildConnectivity();

        std::filesystem::path rules = m_tempDir.Path() / "rules.kicad_dru";

        {
            std::ofstream out( rules );

            out << "(version 1)\n"
                   "(rule gap (constraint diff_pair_gap (min 0.149mm) (opt 0.15mm) (max 0.151mm)))\n"
                   "(rule uncoupled (constraint diff_pair_uncoupled (max "
                << aMaxUncoupled << "mm)))\n";
        }

        bds.m_DRCEngine = std::make_shared<DRC_ENGINE>( board.get(), &bds );
        bds.m_DRCEngine->InitEngine( wxFileName( wxString::FromUTF8( rules.string() ) ) );

        RESULT result;

        bds.m_DRCEngine->SetViolationHandler(
                [&]( const std::shared_ptr<DRC_ITEM>& aItem, const VECTOR2I&, int,
                     const std::function<void( PCB_MARKER* )>& )
                {
                    if( aItem->GetErrorCode() == DRCE_DP_GAP_OUT_OF_RANGE )
                        result.m_gapErrors++;
                    else if( aItem->GetErrorCode() == DRCE_DP_UNCOUPLED_LENGTH_TOO_LONG )
                        result.m_uncoupledErrors++;
                } );

        bds.m_DRCEngine->RunTests( EDA_UNITS::MM, true, false );
        bds.m_DRCEngine->ClearViolationHandler();

        return result;
    }

    SETTINGS_MANAGER         m_settingsManager;
    KI_TEST::SCOPED_TEMP_DIR m_tempDir{ "dp_arc_coupling" };
};

}


BOOST_FIXTURE_TEST_SUITE( DrcDiffPairArcCoupling, DRC_ARC_COUPLING_FIXTURE )


BOOST_AUTO_TEST_CASE( ConcentricBendsAreCoupled )
{
    std::mt19937 rng( 1 );
    int          uncoupled = 0;
    int          gapErrors = 0;
    const int    count = 200;

    for( int i = 0; i < count; i++ )
    {
        double radius = 300000.0 + rng() % 9000000;
        double sweep = i % 2 ? 45.0 : 90.0;
        bool   outerIsP = rng() % 2;
        BEND   bend;

        bend.m_radiusP = radius + ( outerIsP ? WIDTH + GAP : 0.0 );
        bend.m_radiusN = radius + ( outerIsP ? 0.0 : WIDTH + GAP );
        bend.m_startP = bend.m_startN = 45.0 * ( rng() % 8 );
        bend.m_sweepP = bend.m_sweepN = sweep;
        bend.m_reverseP = rng() % 2;
        bend.m_reverseN = rng() % 2;

        RESULT result = Run( bend, "0.001" );

        uncoupled += result.m_uncoupledErrors;
        gapErrors += result.m_gapErrors;
    }

    BOOST_TEST_MESSAGE( "concentric bends reported uncoupled " << uncoupled << " gap errors " << gapErrors << " of "
                                                               << count );
    BOOST_CHECK_EQUAL( uncoupled, 0 );
    BOOST_CHECK_EQUAL( gapErrors, 0 );
}


BOOST_AUTO_TEST_CASE( WrongGapIsReported )
{
    int reported = 0;

    for( int direction = 0; direction < 8; direction++ )
    {
        for( double error : { -20000.0, 20000.0 } )
        {
            BEND bend;

            bend.m_radiusP = 2000000.0;
            bend.m_radiusN = 2000000.0 + WIDTH + GAP + error;
            bend.m_startP = bend.m_startN = 45.0 * direction;
            bend.m_sweepP = bend.m_sweepN = 45.0;
            reported += Run( bend, "0.001" ).m_gapErrors > 0 ? 1 : 0;
        }
    }

    BOOST_CHECK_EQUAL( reported, 16 );
}


BOOST_AUTO_TEST_CASE( PartlyOverlappingBends )
{
    for( int direction = 0; direction < 8; direction++ )
    {
        for( double offset : { -20.0, 20.0 } )
        {
            BOOST_TEST_CONTEXT( "direction " << direction << " offset " << offset )
            {
                BEND bend;

                bend.m_radiusP = 2000000.0;
                bend.m_radiusN = 2300000.0;
                bend.m_startP = 45.0 * direction;
                bend.m_startN = bend.m_startP + offset;
                bend.m_sweepP = bend.m_sweepN = 45.0;

                BOOST_CHECK_EQUAL( Run( bend, "0.79" ).m_uncoupledErrors, 1 );
                BOOST_CHECK_EQUAL( Run( bend, "0.82" ).m_uncoupledErrors, 0 );
            }
        }
    }
}


BOOST_AUTO_TEST_CASE( SeparateBendsAreNotCoupled )
{
    for( int direction = 0; direction < 8; direction++ )
    {
        for( double offset : { -100.0, 60.0, 180.0 } )
        {
            BEND bend;

            bend.m_radiusP = 2000000.0;
            bend.m_radiusN = 2300000.0;
            bend.m_startP = 45.0 * direction;
            bend.m_startN = bend.m_startP + offset;
            bend.m_sweepP = bend.m_sweepN = 45.0;

            BOOST_CHECK_EQUAL( Run( bend, "1.5" ).m_uncoupledErrors, 1 );
        }
    }
}


BOOST_AUTO_TEST_SUITE_END()
