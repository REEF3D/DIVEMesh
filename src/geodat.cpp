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

#include "geodat.h"
#include "dive.h"
#include "lexer.h"
#include "inverse_dist.h"
#include "inverse_dist_local.h"
#include "kriging.h"
#include "gaussian.h"

geodat::geodat(lexer *p, dive *a)
{
    dd=3;

    printcount=0;

    for(n=0; n<p->G10; ++n)
    {
        p->G10_x[n] *= p->G12_x;
        p->G10_y[n] *= p->G12_y;
        p->G10_z[n] *= p->G12_z;
    }

    for(n=0; n<p->G10; ++n)
    {
        p->G10_x[n] += p->G11_x;
        p->G10_y[n] += p->G11_y;
        p->G10_z[n] += p->G11_z;
    }

    if(p->G23==1)
    for(n=0; n<p->G10; ++n)
    p->G10_z[n] *= -1.0;


    if(p->G15==1)
    pipol = new inverse_dist(p,a);
    else if(p->G15==2)
    pipol = new inverse_dist_local(p,a);
    else if(p->G15==3 || p->G15==4)
    {
        p->G36_select=1;
        pipol = new kriging(p,a,p->G10,p->G10_x,p->G10_y,p->G10_z);
    }
    else if(p->G15==5)
    pipol = new gaussian(p,a);

    p->Np=p->G10;
    print(p,a,p->Np,p->G10_x,p->G10_y,p->G10_z,1);

    p->Darray(XC,p->knox+14);
    p->Darray(YC,p->knoy+14);
}

geodat::~geodat()
{
    delete pipol;
    delete[] XC;
    delete[] YC;
}

void geodat::start(lexer* p, dive* a, field2d &bed, field &dist)
{
    cout<<"geodat  Np_0: "<<p->G10<<endl;
    p->Np=p->G10;

    if(p->G39==1)
    remove_bounds(p,a);

    // point bins are only used by the point checks, hole fill and geo patch
    const bool use_bins = (p->G36_select==1 || p->G37_select==1 || p->G51==1 || p->G60==1);

    if(use_bins)
    setup_ijk(p,a,p->G10_x,p->G10_y,p->G10_z,p->XP,p->YP,p->knox,p->knoy);

    if(p->G36_select==1)
    pointcheck_radius(p,a,p->G10_x,p->G10_y,p->G10_z);

    if(p->G37_select==1)
    pointcheck_random(p,a,p->G10_x,p->G10_y,p->G10_z);

    if(p->G51==1)
    {
        setup_ijk(p,a,p->G10_x,p->G10_y,p->G10_z,p->XP,p->YP,p->knox,p->knoy);
        setup_ijk_delete(p,a,p->knox,p->knoy);
        setup_ijk(p,a,p->G10_x,p->G10_y,p->G10_z,p->XP,p->YP,p->knox,p->knoy);

        holecheck(p,a,p->G10_x,p->G10_y,p->G10_z);
    }

    coarsen(p,a);

    // geo_patch
    if(p->G60==1)
    geo_patch(p,a,p->G10_x,p->G10_y,p->G10_z,p->Np);

    if(use_bins)
    setup_ijk_delete(p,a,p->knox,p->knoy);

    print(p,a,p->Np,p->G10_x,p->G10_y,p->G10_z,1);

    pipol->start(p,a,p->Np,p->G10_x,p->G10_y,p->G10_z,XC,YC,kx,ky,topof);

    prolong(p,a,bed);

    // the coarse bed of the interpolation is no longer needed (8 bytes per column)
    p->del_Darray(topof,kx+2*dd+1,ky+2*dd+1);

    // fine bed for the refined levels of REEF3D::SFLOW (G 70, amr-bed.dat)
    if(p->G70>0)
    fine_bed(p,a,bed);

    dryside(p,a,bed);

    filter(p,a,bed);

    // the distance field exists only with S/T entities (print_vts takes the geodat distance otherwise)
    if(dist.allocated())
    LOOP
    dist(i,j,k) = -bed(i,j) + p->ZP[KP];

    // the combined bed level (bedlevel::start) takes the geodat bed as it is: no floor at zmin
}

void geodat::gcb_estimate(lexer *p, dive *a, field2d &bed)
{
    int qn;
    double zval;

    intfield gd(p);

    for(qn=0; qn<p->M10;qn++)
    {
        if(p->G9==1)
        a->topo_gcb[qn]=0;
        else if(p->G9==2)
        a->solid_gcb[qn]=0;
    }

    MALOOP
    gd(i,j,k)=-1;

    LOOP
    {
        zval = p->ZP[KP] + p->zmin;

        if(zval>=bed(i,j))
        gd(i,j,k)=1;
    }

    n=0;
    NLOOP
    {
        SUBLOOP
        {
            if(gd(i,j,k)==1 && (gd(i-1,j,k)==-1 || gd(i+1,j,k)==-1 || gd(i,j-1,k)==-1 || gd(i,j+1,k)==-1 || gd(i,j,k-1)==-1 || gd(i,j,k+1)==-1))
            {
                if(p->G9==1)
                ++a->topo_gcb[qn];
                else if(p->G9==2)
                ++a->solid_gcb[qn];
            }

        }
        ++n;
    }
}

void geodat::dryside(lexer *p, dive *a, field2d &bed)
{
    if(p->G24==1)
    XYLOOP
    if(bed(i,j)>p->G24_h)
    bed(i,j) += p->G24_dz;

    if(p->G25==1)
    XYLOOP
    if(bed(i,j)>p->G25_h)
    bed(i,j) *= p->G25_fz;
}
