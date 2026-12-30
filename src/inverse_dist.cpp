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

#include "inverse_dist.h"
#include "dive.h"
#include "lexer.h"
#include <cmath>
#include <sstream>

#ifdef _OPENMP
#include <omp.h>
#endif

inverse_dist::inverse_dist(lexer *p, dive *a)
{
}

void inverse_dist::start(lexer *p, dive *a, int numpt, double *Fx, double *Fy, double *Fz, double *XC, double *YC, int kx, int ky, double **f)
{
    long long counter=0;

    int progress_output_interval = 1000;
    if((long long)p->knox*p->knoy*p->knoz>1000000)
    progress_output_interval = 100000;

    #pragma omp parallel for collapse(2) schedule(dynamic)
    for(int i=0; i<kx; ++i)
    for(int j=0; j<ky; ++j)
    {
        f[i+3][j+3] = gxy(p,i,j,Fx,Fy,Fz,XC,YC);

        long long done;
        #pragma omp atomic capture
        done = ++counter;

        if(done%progress_output_interval==0)
        {
            std::stringstream ss;
            ss<<"> processed cells: "<<done<<endl;
            cout<<ss.str();
        }
    }
}

double inverse_dist::gxy(lexer *p, int i, int j, double *Fx, double *Fy, double *Fz, double *XC, double *YC)
{
    const double xc = XC[IP];
    const double yc = YC[JP];

    double g=0.0;
    double wsum=0.0;

    // points at the cell centre (dist <= 1e-10): the cell takes their value
    double zcentre=0.0;
    int ncentre=0;

    // local loop index: the member n is shared between OpenMP threads
    for(int q=0; q<p->Np; ++q)
    {
        const double xcF = xc-Fx[q];
        const double ycF = yc-Fy[q];

        if(sqrt(xcF*xcF + ycF*ycF)<=1.0e-10)
        {
            zcentre += Fz[q];
            ++ncentre;
            continue;
        }

        const double weight = w(xcF,ycF,p->G35);
        wsum += weight;

        g += (weight*Fz[q]);
    }

    if(ncentre>0)
    return zcentre/double(ncentre);

    g/=wsum;

    return g;
}

double inverse_dist::w(double xcF, double ycF, double G35)
{
    double dist = sqrt(xcF*xcF + ycF*ycF);

    dist = pow(1.0/dist,G35);

    return dist;
}
