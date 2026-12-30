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

#include"lexer.h"
#include<iomanip>
#include<cmath>

// B 101, 102, 103 10: the cell faces from x-, y- or z-spacing.dat, one number per face from the lower to the upper end of
// the domain. The first face lies at xmin, the last one at xmax and the others in proportion, so the file may hold shares of
// the length (0 .. 1), distances or coordinates.
// It was xmin + val*xmax, right for xmin = 0 only: the domain -52 .. 440 ended at 388. Files that make up for this,
// (x - xmin)/xmax, give the same grid as before.
void lexer::spacing_file(const char *name, double a, double b, vector<double> &X)
{
    ifstream file(name, ios_base::in);

    if(!file)
    {
        cout<<endl<<"!!! "<<name<<" not found in the case folder (B 101, 102, 103 10) !!!"<<endl<<endl;
        exit(1);
    }

    X.clear();
    double val;
    while(file>>val)
    X.push_back(val);

    if(!file.eof())
    {
        cout<<endl<<"!!! "<<name<<": no number after row "<<X.size()<<" !!!"<<endl<<endl;
        exit(1);
    }

    if(X.size()<2)
    {
        cout<<endl<<"!!! "<<name<<": at least two cell faces are needed !!!"<<endl<<endl;
        exit(1);
    }

    const double x0 = X.front(), l = X.back() - X.front();

    // (x - xmin)/xmax with xmax < 0 falls from row to row
    for(size_t n=1; n<X.size(); ++n)
    if((X[n]-X[n-1])*l<=0.0)
    {
        cout<<endl<<"!!! "<<name<<": the cell faces are not in order at row "<<n+1<<" ("<<X[n-1]<<", "<<X[n]<<") !!!"<<endl<<endl;
        exit(1);
    }

    for(double &x : X)
    x = a + ((x-x0)/l)*(b-a);
}

void lexer::createspace()
{
    if(B2==0)
    {
        knox = std::round((xmax-xmin)/dx);
        knoy = std::round((ymax-ymin)/dx);
        knoz = std::round((zmax-zmin)/dx);
    }
    else if(B2==1)
    {
        knox = B2_knox;
        knoy = B2_knoy;
        knoz = B2_knoz;
    }

    if(B101==8)
    {
        knox = B121_N1 + B121_N2 + B121_N3;
    }
    else if(B101==9)
    {
        knox = B124_N1 + B124_N2 + B124_N3;
    }
    else if(B101==10)
    {
        vector<double> X;
        spacing_file("x-spacing.dat",xmin,xmax,X);
        knox=int(X.size())-1;
    }
    else if (B101 == 11)
    {
        knox = cellBasedSpacing(xmin, xmax, B127_pf, B127_df, B127_dx_min, B127_dx_max, B127_r);
    }

    if(B102==8)
    {
        knoy = B122_N1 + B122_N2 + B122_N3;
    }
    else if(B102==9)
    {
        knoy = B125_N1 + B125_N2 + B125_N3;
    }
    else if(B102==10)
    {
        vector<double> X;
        spacing_file("y-spacing.dat",ymin,ymax,X);
        knoy=int(X.size())-1;
    }
    else if (B102 == 11)
    {
        knoy = cellBasedSpacing(ymin, ymax, B128_pf, B128_df, B128_dx_min, B128_dx_max, B128_r);
    }

    if(B103==8)
    {
        knoz = B123_N1 + B123_N2 + B123_N3;
    }
    else if(B103==9)
    {
        knoz = B126_N1 + B126_N2 + B126_N3;
    }
    else if(B103==10)
    {
        vector<double> X;
        spacing_file("z-spacing.dat",zmin,zmax,X);
        knoz=int(X.size())-1;
    }
    else if (B103 == 11)
    {
        knoz = cellBasedSpacing(zmin, zmax, B129_pf, B129_df, B129_dx_min, B129_dx_max, B129_r);
    }


    if(B2==0)
    {
        DXM = dx;
    }
    else if(B2==1)
    {
        DXM = dx = (1./3.0) * ((xmax-xmin)/double(knox) + (ymax-ymin)/double(knoy) + (zmax-zmin)/double(knoz));
    }

    cout<<"DXM: "<<DXM<<endl;

    cout<<"xma: "<<xma<<" yma: "<<yma<<" zma: "<<zma<<endl;
    cout<<"xmin: "<<xmin<<" ymin: "<<ymin<<" zmin: "<<zmin<<endl;
    cout<<"xmax: "<<xmax<<" ymax: "<<ymax<<" zmax: "<<zmax<<endl;
    cout<<"knox: "<<knox<<" knoy: "<<knoy<<" knoz: "<<knoz<<endl;
    cout<<"base_cellnum3D: "<<(long long)knox*knoy*knoz<<endl;
    cout<<"base_cellnum2D: "<<(long long)knox*knoy<<endl;

    cout<<"field: "<<(long long)(knox+2*xma)*(knoy+2*yma)*(knoz+2*zma)<<endl;
    cout<<"slice: "<<(long long)(knox+2*xma)*(knoy+2*yma)<<endl<<endl;
}

void lexer::tri_space()
{
    trinum = trinum_stl+trinum_solid+trinum_topo;

    // create arrays
    Darray(tri_x,trinum,3);
    Darray(tri_y,trinum,3);
    Darray(tri_z,trinum,3);

    Darray(trivec_x,trinum);
    Darray(trivec_y,trinum);
    Darray(trivec_z,trinum);

    cout<<"TRINUM: "<<trinum<<endl;
}
