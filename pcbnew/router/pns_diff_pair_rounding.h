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

#ifndef __PNS_DIFF_PAIR_ROUNDING_H
#define __PNS_DIFF_PAIR_ROUNDING_H

#include <vector>

#include <geometry/shape_line_chain.h>

namespace PNS {

class NODE;
class LINE;
struct COLLISION_SEARCH_OPTIONS;

struct DP_CORNER_RADIUS
{
    VECTOR2I m_vertexP;
    double   m_innerRadius = 0.0;
};


struct DP_LANE_RADIUS
{
    VECTOR2I m_vertex;
    double   m_radius = 0.0;
    bool     m_isP = true;
};


struct DP_ROUNDING_PARAMS
{
    int m_spacing = 0;
    int m_tolerance = 0;
    int m_maxInnerRadius = 0;
    int m_minEndLength = 0;

    bool m_restore = false;
    bool m_smoothJogs = true;

    std::vector<DP_CORNER_RADIUS> m_cornerRadii;
    std::vector<DP_LANE_RADIUS>   m_laneRadii;
};


struct DP_ROUNDING_RESULT
{
    SHAPE_LINE_CHAIN m_p;
    SHAPE_LINE_CHAIN m_n;
    int              m_roundedCorners = 0;
    int              m_droppedCorners = 0;
    int              m_acuteCorners = 0;
    int              m_laneCorners = 0;
};


DP_ROUNDING_RESULT RoundDiffPairCorners( const SHAPE_LINE_CHAIN& aP, const SHAPE_LINE_CHAIN& aN,
                                         const DP_ROUNDING_PARAMS& aParams );

bool UnroundDiffPairCorners( SHAPE_LINE_CHAIN& aP, SHAPE_LINE_CHAIN& aN, DP_ROUNDING_PARAMS& aParams );

void SquareDiffPairCorners( SHAPE_LINE_CHAIN& aP, SHAPE_LINE_CHAIN& aN, const DP_ROUNDING_PARAMS& aParams,
                            bool aFreeEnd );

bool RespaceNarrowEnds( SHAPE_LINE_CHAIN& aP, SHAPE_LINE_CHAIN& aN, int aSpacing, int aTolerance );

bool LineCollidesWithArcs( NODE* aNode, const LINE& aLine, const COLLISION_SEARCH_OPTIONS& aOpts );

}

#endif // __PNS_DIFF_PAIR_ROUNDING_H
