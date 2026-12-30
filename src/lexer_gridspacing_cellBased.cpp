/*--------------------------------------------------------------------
DIVEMesh
Copyright 2008-2026 Hans Bihs

This file is part of DIVEMesh.

DIVEMesh is free software; you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, see <http://www.gnu.org/licenses/>.
--------------------------------------------------------------------
Author: Tobias Martin
--------------------------------------------------------------------*/

#include "lexer.h"
#include <vector>
#include <algorithm>

double lexer::cellBasedSpacing(const double& coord_start, const double& coord_end, const double& focus_point,
                               const double& delta_focus, const double& minDx, const double& maxDx, const double& cellRatio)
{
    int nKnot = 0;

    cellBasedSpacing(coord_start, coord_end, focus_point, delta_focus, minDx, maxDx, cellRatio, nKnot);

    return nKnot;
}

// Focus zone of delta_focus_aim around focus_point with cells of minDx, from its ends to the ends of the domain cells that
// grow by cellRatio up to maxDx. The zone ends at the domain at the latest: where it reaches the end there are no growing
// cells on that side
void lexer::cellBasedSpacing(const double& coord_start, const double& coord_end, const double& focus_point,
                             const double& delta_focus_aim, const double& minDx, const double& maxDx, const double& cellRatio,
                             int& cellIndex)
{
    double delta_focus = delta_focus_aim;
    double z_1 = coord_start;
    double z_2 = focus_point - delta_focus/2;
    double z_3 = focus_point + delta_focus/2;
    double z_4 = coord_end;

    z_2 = MIN(MAX(z_2,z_1),z_4);
    z_3 = MIN(MAX(z_3,z_1),z_4);

    vector<double> CN;
    double dz;

    // the growing cells from the last node on to the end of the domain, s: -1 downwards, 1 upwards
    auto grow = [&](double end, double s)
    {
        dz = minDx;
        for (int i = 1; i < 10000 && s*CN.back() < s*end; i++)
        {
            dz = cellRatio*dz;
            if (dz > maxDx)
            {
                dz = maxDx;
            }

            CN.push_back(CN.back() + s*dz);

            if (s*CN.back() > s*end)
            {
                CN.back() = end;
                break;
            }
        }
    };

    // the cells of the focus zone, from the last node on to z_3
    auto focus = [&]()
    {
        delta_focus = z_3 - z_2;

        if (delta_focus <= 0.0)
        return;

        double nKnot = MAX(round(delta_focus/minDx),1.0);
        dz = delta_focus/nKnot;

        for (int i = 0; i < nKnot-1; i++)
        {
            CN.push_back(CN.back() + dz);
        }

        CN.push_back(z_3);
    };


    // Check mesh: a small cell at an end of the domain moves the end of the focus zone

    CN.push_back(z_2);
    grow(z_1,-1.0);
    reverse(CN.begin(), CN.end());

    if (CN.size() > 1)
    {
        double next = CN.size() > 2 ? CN[2] - CN[1] : minDx;

        if (next/(CN[1] - CN[0]) > cellRatio)
        {
            z_2 = z_2 - (CN[1] - CN[0]);
        }
    }

    focus();

    if (CN.back() < z_4)
    {
        grow(z_4,1.0);
        int size = CN.size();
        double last = CN[size-1] - CN[size-2];
        double next = size > 2 ? CN[size-2] - CN[size-3] : minDx;

        if (next/last > cellRatio)
        {
            z_3 = MIN(focus_point + delta_focus/2 + fabs(last)/2.0, z_4);
        }
    }


    // Generate mesh

    CN.clear();
    CN.push_back(z_2);
    grow(z_1,-1.0);
    reverse(CN.begin(), CN.end());

    focus();

    bool grown = CN.back() < z_4;
    grow(z_4,1.0);

    // Correction

    const double small = MIN(1e-3,0.5*minDx);
    int size = CN.size();

    if (z_2 > z_1 && size > 2 && (CN[1] - CN[0]) < small)
    {
        CN.erase(CN.begin());
        CN[0] = z_1;
    }

    size = CN.size();

    if (grown && size > 2)
    {
        if (((CN[size-1]-CN[size-2]) < small) || ( (CN[size-1]-CN[size-2])/(CN[size-2]-CN[size-3]) < 0.3 ))
        {
            CN.pop_back();
            CN.back() = z_4;
        }
        else if ( (CN[size-1]-CN[size-2])/(CN[size-2]-CN[size-3]) < 0.7 )
        {
            double d = (CN.back()-CN[size-3])/2.0;
            CN.pop_back();
            CN.pop_back();
            CN.push_back(CN.back() + d);
            CN.push_back(z_4);
        }
    }


    // Determine field size
    if (cellIndex == 0)
    {
        cellIndex = CN.size() - 1;
    }
    else
    {
        // Write field

        if (cellIndex == 1)  // x-field
        {
            for (int i = 0; i <= knox; i++)
            {
                XN[i + marge] = CN[i];
            }
        }
        else if (cellIndex == 2) // y-field
        {
            for (int i = 0; i <= knoy; i++)
            {
                YN[i + marge] = CN[i];
            }
        }
        else    // z-field
        {
            for (int i = 0; i <= knoz; i++)
            {
                ZN[i + marge] = CN[i];
            }
        }
    }
}
