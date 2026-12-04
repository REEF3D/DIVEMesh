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
#include "interpolation.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

/*--------------------------------------------------------------------
Fine bed for the refined levels of REEF3D::SFLOW (G 70 r; REEF3D G 60 1 reads it).

The grid holds the geodat bed at its own cell size.  The patches of a mesh refinement in REEF3D take the bed of level 0
prolonged level by level unless amr-bed.dat gives them a finer one (REEF3D sflow_amr_bed.cpp).  G 70 r writes that file
from the same points as the grid bed (after G 11, G 12, G 23, G 39 and the point checks): one tile of r x r samples per
grid cell (r = 2^G 1 of REEF3D for the finest level), over the domain or the box of G 71.  Sample (i,j) lies at the centre
x0 + (i+0.5) dx, y0 + (j+0.5) dx of the cells of the finest level, dx = cell size / r.

- Points on a regular lattice (every x with every y, equal steps, as a DEM or the Monai benchmark): bilinear between the
  lattice points; outside the lattice no data (nan, REEF3D keeps the prolonged bed there).  An inverse-distance weight
  would smooth the detail the tile is for.
- Scattered points: the interpolation of the grid bed (G 15) at the sample centres.

A grid cell whose samples all have data takes their mean as its bed.  REEF3D gives a refined cell the bed of its parent
plus the deviation of its samples from those of its siblings; with the mean in the grid the finest level carries the
samples themselves, and level 0 the cell mean of the same data (an interpolated point value at the cell centre would
shift the bed of all its children by the difference: a dike under the centre of a coarse cell raised its whole area).
A uniform run with G 70 1 has the same bed as the finest level of a refined run with G 70 r.

The dry side and the filters of the grid bed (G 24, G 25, G 31, G 32) act on the grid bed after this; the tile keeps
the samples.
--------------------------------------------------------------------*/

namespace
{
    // the sorted distinct values of v, true if they are equally spaced (relative tolerance tol of the step)
    bool lattice_axis(std::vector<double> v, std::vector<double> &u, double tol)
    {
        std::sort(v.begin(),v.end());
        u.clear();

        for(double x : v)
        if(u.empty() || x-u.back()>1.0e-9*std::max(1.0,std::fabs(x)))
        u.push_back(x);

        if(u.size()<2)
        return false;

        const double d = (u.back()-u.front())/double(u.size()-1);

        for(size_t n=1; n<u.size(); ++n)
        if(std::fabs(u[n]-u[n-1]-d)>tol*d)
        return false;

        return true;
    }
}

void geodat::fine_bed(lexer *p, dive *a, field2d &bed)
{
    const int r = p->G70;
    const double fdx = p->DXM/double(r);

    double x0 = p->xmin, x1 = p->xmax, y0 = p->ymin, y1 = p->ymax;

    if(p->G71==1)
    {
        x0 = std::max(p->G71_xs,p->xmin);
        x1 = std::min(p->G71_xe,p->xmax);
        y0 = std::max(p->G71_ys,p->ymin);
        y1 = std::min(p->G71_ye,p->ymax);
    }

    const int nx = std::max(1,int(std::floor((x1-x0)/fdx + 0.5)));
    const int ny = std::max(1,int(std::floor((y1-y0)/fdx + 0.5)));
    const int N = p->Np;

    cout<<"fine bed (G 70 "<<r<<"): "<<nx<<" x "<<ny<<" samples of "<<fdx<<" m from ("<<x0<<", "<<y0<<")"<<endl;

    std::vector<float> z((size_t)nx*ny,NAN);

    // ---- regular lattice: bilinear
    std::vector<double> ux, uy;
    bool lat = N>=4
            && lattice_axis(std::vector<double>(p->G10_x,p->G10_x+N),ux,1.0e-4)
            && lattice_axis(std::vector<double>(p->G10_y,p->G10_y+N),uy,1.0e-4)
            && (size_t)N==ux.size()*uy.size();

    if(lat)
    {
        const size_t mx = ux.size(), my = uy.size();
        const double lx = (ux.back()-ux.front())/double(mx-1);
        const double ly = (uy.back()-uy.front())/double(my-1);
        std::vector<double> Z(mx*my,NAN);

        for(int n=0; n<N; ++n)
        {
            const long i = std::lround((p->G10_x[n]-ux.front())/lx);
            const long j = std::lround((p->G10_y[n]-uy.front())/ly);

            if(i>=0 && i<(long)mx && j>=0 && j<(long)my)
            Z[(size_t)j*mx+i] = p->G10_z[n];
        }

        for(int j=0; j<ny; ++j)
        for(int i=0; i<nx; ++i)
        {
            const double xs = x0 + (i+0.5)*fdx, ys = y0 + (j+0.5)*fdx;
            const double fx = (xs-ux.front())/lx, fy = (ys-uy.front())/ly;

            if(fx<-1.0e-9 || fy<-1.0e-9 || fx>double(mx-1)+1.0e-9 || fy>double(my-1)+1.0e-9)
            continue;

            const int ia = std::min(std::max(int(std::floor(fx)),0),int(mx)-2);
            const int ja = std::min(std::max(int(std::floor(fy)),0),int(my)-2);
            const double wx = std::min(std::max(fx-ia,0.0),1.0), wy = std::min(std::max(fy-ja,0.0),1.0);

            const double v = (1.0-wy)*((1.0-wx)*Z[(size_t)ja*mx+ia]     + wx*Z[(size_t)ja*mx+ia+1])
                           +      wy *((1.0-wx)*Z[(size_t)(ja+1)*mx+ia] + wx*Z[(size_t)(ja+1)*mx+ia+1]);

            z[(size_t)j*nx+i] = float(v);
        }

        cout<<"fine bed: the points form a "<<mx<<" x "<<my<<" lattice, bilinear"<<endl;
    }

    // ---- scattered points: the interpolation of the grid bed at the sample centres
    else
    {
        const int m = marge;
        std::vector<double> XF(nx+2*m+5), YF(ny+2*m+5);

        for(int i=-m; i<nx+m; ++i)
        XF[i+m] = x0 + (i+0.5)*fdx;

        for(int j=-m; j<ny+m; ++j)
        YF[j+m] = y0 + (j+0.5)*fdx;

        double **f;
        p->Darray(f,nx+2*dd+1,ny+2*dd+1);

        pipol->start(p,a,N,p->G10_x,p->G10_y,p->G10_z,XF.data(),YF.data(),nx,ny,f);

        for(int j=0; j<ny; ++j)
        for(int i=0; i<nx; ++i)
        z[(size_t)j*nx+i] = float(f[i+3][j+3]);

        p->del_Darray(f,nx+2*dd+1,ny+2*dd+1);

        cout<<"fine bed: scattered points, interpolation G 15 "<<p->G15<<endl;
    }

    // the grid cells inside the tile: the mean of their samples (sample centres in [XN_i, XN_i+1) x [YN_j, YN_j+1))
    long nmean = 0;
    XYLOOP
    {
        const int i0 = std::max(0,int(std::ceil((p->XN[IP]-x0)/fdx - 0.5 - 1.0e-9)));
        const int i1 = std::min(nx,int(std::ceil((p->XN[IP1]-x0)/fdx - 0.5 - 1.0e-9)));
        const int j0 = std::max(0,int(std::ceil((p->YN[JP]-y0)/fdx - 0.5 - 1.0e-9)));
        const int j1 = std::min(ny,int(std::ceil((p->YN[JP1]-y0)/fdx - 0.5 - 1.0e-9)));

        // the whole cell inside the tile
        if(p->XN[IP]<x0-1.0e-9*fdx || p->XN[IP1]>x0+nx*fdx+1.0e-9*fdx || p->YN[JP]<y0-1.0e-9*fdx || p->YN[JP1]>y0+ny*fdx+1.0e-9*fdx)
        continue;

        if(i1<=i0 || j1<=j0)
        continue;

        double s = 0.0;
        bool ok = true;

        for(int jj=j0; jj<j1 && ok; ++jj)
        for(int ii=i0; ii<i1; ++ii)
        {
            const float v = z[(size_t)jj*nx+ii];

            if(!std::isfinite(v))
            {
                ok = false;
                break;
            }

            s += v;
        }

        if(ok)
        {
            bed(i,j) = s/double((i1-i0)*(j1-j0));
            ++nmean;
        }
    }

    cout<<"fine bed: "<<nmean<<" grid cells take the mean of their samples as their bed"<<endl;

    FILE *out = fopen("amr-bed.dat","w");

    if(out==nullptr)
    {
        cout<<"fine bed (G 70): amr-bed.dat cannot be written"<<endl;
        return;
    }

    fprintf(out,"# DIVEMesh G 70 %d: fine bed for REEF3D SFLOW mesh refinement (G 60 1), from geo.dat (%s)\n",
            r,lat ? "lattice, bilinear" : "scattered, G 15");
    fprintf(out,"tile %d %d %.12g %.12g %.12g\n",nx,ny,x0,y0,fdx);

    long nnan = 0;
    for(int j=0; j<ny; ++j)
    {
        for(int i=0; i<nx; ++i)
        {
            const float v = z[(size_t)j*nx+i];

            if(std::isfinite(v))
            fprintf(out,i>0 ? " %.7g" : "%.7g",double(v));
            else
            {
            fprintf(out,i>0 ? " nan" : "nan");
            ++nnan;
            }
        }
        fprintf(out,"\n");
    }

    fclose(out);

    cout<<"fine bed: amr-bed.dat written"<<(nnan>0 ? ", " : "")<<(nnan>0 ? std::to_string(nnan)+" samples outside the lattice (nan)" : string(""))<<endl;
}
