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
Author: Hans Bihs
--------------------------------------------------------------------*/

#include"slice.h"
#include"dive.h"
#include"lexer.h"

slice::slice(lexer *p, dive *a)
{
}

// Column flags (flagslice: the 2D grid of the models on sigma and depth-integrated grids; the MPI slice surfaces and the
// SLFL section of the grid file follow them). A column is fluid where the centre of one of its cells is fluid.
// For the models on a sigma or depth-integrated grid (REEF3D A 10 2 SFLOW, 3 FNPF, 5 NHFLOW, 7 SEASTATE) the cells in z
// are only the layers of the column, and its bed is the bed level. There a column is fluid as well where the bed level
// lies between the centre of its top cell and the top of the domain (a solid through the top stays a wall).
// Before, with few cells in z a beach ended in a vertical wall at the centre of the top cell. Synolakis breaking case
// (domain 1.6 m, beach to 1.461 m): with 2 / 4 cells in z a wall 0.2 / 0.4 d above the still water level, where the
// run-up of 0.45 d piled up; worst profile error 0.64 / 0.24 instead of 0.13 / 0.12.
// B 7: 0 from the A 10 of the REEF3D ctrl.txt in the same folder (default; without ctrl.txt: 1), 1 the cell centres
// only (CFD), 2 with the bed level (sigma and depth-integrated grids).
// Architect: Hans Bihs
#include<fstream>
#include<sstream>
#include<string>

namespace
{
// A 10 of the REEF3D control file ctrl.txt in the working folder, -1 without
int reef3d_model()
{
    std::ifstream f("ctrl.txt");
    std::string line;
    int m=-1;

    while(std::getline(f,line))
    {
        std::istringstream ls(line);
        char c=0;
        int n=0, v=0;
        if(ls>>c>>n>>v && c=='A' && n==10)
        m = v;
    }
    return m;
}
}

void slice::start(lexer* p, dive* a)
{
    std::cout<<"slice"<<std::endl;

    int rule = p->B7;

    if(rule==0)
    {
    const int m = reef3d_model();
    rule = (m==2 || m==3 || m==5 || m==7) ? 2 : 1;
    }

    XYMALOOP
    a->flagslice(i,j)=-10;

    LOOP
    {
        if(a->flag(i,j,k)==1 && a->solid_at(i,j,k)>0)
        a->flagslice(i,j)=1;
    }

    if(rule==2)
    {
    // a column whose cell centres are all solid: fluid where the bed level (the highest surface of the solids, the
    // topography and the geodata below the top of the domain) lies between the centre of the top cell and the top of the
    // domain. A solid through the top of the domain (a pier, a wall) has no surface there: the column stays solid
    const double ztop = p->ZN[p->knoz+marge];
    const double zctop = p->ZP[p->knoz-1+marge];
    const double tol = 1.0e-9*MAX(fabs(ztop),1.0);
    int added=0;

        XYLOOP
        if(a->flagslice(i,j)<0)
        {
            bool in=false;
            KLOOP
            if(a->flag(i,j,k)==1)
            in=true;

            if(in && a->bedlevel(i,j)>zctop && a->bedlevel(i,j)<ztop-tol)
            {
            a->flagslice(i,j)=1;
            ++added;
            }
        }

    std::cout<<"slice: column flags of a sigma or depth-integrated grid (B 7 "<<p->B7<<"): solid where the bed reaches the top of the domain ("<<added<<" columns more than by the cell centres)"<<std::endl;
    }
}
