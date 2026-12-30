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

#include "decomp.h"
#include <sys/stat.h>

decomp::decomp()
{
    mkdir("./DIVEMesh_Decomp",0777);

    ddout.open("./DIVEMesh_Decomp/DIVEMesh-Decomposition.txt");
}

void decomp::start(lexer* p, dive* a)
{
    cout<<"decomposition"<<endl;

    p->Iarray(subcell,p->M10+10);

    p->Iarray(xcount,p->M10+10);
    p->Iarray(ycount,p->M10+10);
    p->Iarray(zcount,p->M10+10);

    p->Iarray(xcross,a->knox+10);
    p->Iarray(ycross,a->knoy+10);
    p->Iarray(zcross,a->knoz+10);

    partition_input_check(p,a);

    // M 20 2 and 5 are retired: the automatic partition of M 20 1 chooses by the load
    if(p->M20==2 || p->M20==5)
    {
        cout<<"M 20 "<<p->M20<<" is no longer used: M 20 1, the partition is chosen automatically"<<endl;
        p->M20 = 1;
    }

    if(p->M20==1)
    {
        partition_auto(p,a);
    }
    else if(p->M20==3)
    {
        a->mx=p->M30_x;
        a->my=p->M30_y;
        a->mz=p->M30_z;
        partition(p,a);
    }
    else if(p->M20==4)
    {
        partition_manual(p,a);
    }

    partition_verify(p,a);

    print_partition(p,a);

    neighbors(p,a);
    knoxcalc(p,a);
    periodic_ini(p,a);
    mem_alloc(p,a);
    parasurface(p,a);
    paracosurface(p,a);
    cornersurface(p,a);

    // periodicBC
    periodic_nb(p,a);
    periodic_surf(p,a);
    periodic_count(p,a);

    surfcount(p,a);
    cornercount(p,a);

    paraslicesurface(p,a);
    paraslicecosurface(p,a);
    slicesurfcount(p,a);
    slicecornercount(p,a);

    cout<<"partition: "<<a->mx<<" "<<a->my<<" "<<a->mz<<" "<<endl;

    // print partition planes
    partition_planes(p,a);
    decomp_vtp(p,a);
}

int decomp::partition_check(lexer* p, dive* a)
{
    int checker=0;
    alpha=0.75;

    for(n=0;n<nodes+5;n++)
    partcount[n]=0;

    LOOP
    if(a->flag(i,j,k)>0)
    partcount[a->subgrid(i,j,k)]++;

    maxel=int(active/p->M10);

    count=0;

    for(n=1;n<=a->mx*a->my*a->mz;n++)
    if(partcount[n]>int(maxel*alpha))
    count++;


    if(count==p->M10)
    checker=1;

    return checker;
}

void decomp::neighbors(lexer* p,dive* a)
{
    p->Iarray(a->sgfield, a->mx+2, a->my+2, a->mz+2);

    NMALOOP
    a->sgfield[aa][bb][cc]=-1;

    NLOOP
    a->sgfield[aa][bb][cc]=PARANUM;

    count=0;
    NLOOP
    {
        count++;

        a->nbpara1[count]=a->sgfield[aa-1][bb][cc]-1;
        a->nbpara2[count]=a->sgfield[aa][bb+1][cc]-1;
        a->nbpara3[count]=a->sgfield[aa][bb-1][cc]-1;
        a->nbpara4[count]=a->sgfield[aa+1][bb][cc]-1;
        a->nbpara5[count]=a->sgfield[aa][bb][cc-1]-1;
        a->nbpara6[count]=a->sgfield[aa][bb][cc+1]-1;
    }

    // MPI_GRAPH
    count=0;
    for(n=1;n<p->M10+1;++n)
    {
        if(a->nbpara1[n]>-1)
        {
            a->mpi_edges[count]=a->nbpara1[n];
            ++count;
        }

        if(a->nbpara2[n]>-1)
        {
            a->mpi_edges[count]=a->nbpara2[n];
            ++count;
        }

        if(a->nbpara3[n]>-1)
        {
            a->mpi_edges[count]=a->nbpara3[n];
            ++count;
        }

        if(a->nbpara4[n]>-1)
        {
            a->mpi_edges[count]=a->nbpara4[n];
            ++count;
        }

        if(a->nbpara5[n]>-1)
        {
            a->mpi_edges[count]=a->nbpara5[n];
            ++count;
        }

        if(a->nbpara6[n]>-1)
        {
            a->mpi_edges[count]=a->nbpara6[n];
            ++count;
        }

        a->mpi_index[n]=count;
    }
    a->mpi_edgenum=count;
}

void decomp::knoxcalc(lexer* p, dive*a)
{
    for(n=0;n<=p->M10;n++)
    {
        a->subknox[n]=0;
        a->subknoy[n]=0;
        a->subknoz[n]=0;
    }

    // the extents of the subdomains (as the maximum over their cells before, without the loop over the cells)
    n=0;
    NLOOP
    {
        ++n;

        const int ni = a->xnode[aa]-a->xnode[aa-1];
        const int nj = a->ynode[bb]-a->ynode[bb-1];
        const int nk = a->znode[cc]-a->znode[cc-1];

        if(ni>0 && nj>0 && nk>0)
        {
            a->subknox[n]=ni;
            a->subknoy[n]=nj;
            a->subknoz[n]=nk;
        }
    }
}

void decomp::mem_alloc(lexer *p, dive *a)
{
    // size_t: 3*knox*knoy*mz is above INT_MAX for large grids (14500 x 59500 columns: 2.6e9)
    size_t xsurf,ysurf,zsurf,maxsurf;
    size_t xco,yco,zco;

    xsurf = size_t(3)*size_t(p->knoy)*size_t(p->knoz)*size_t(a->mx);
    ysurf = size_t(3)*size_t(p->knox)*size_t(p->knoz)*size_t(a->my);
    zsurf = size_t(3)*size_t(p->knox)*size_t(p->knoy)*size_t(a->mz);

    maxsurf=0;
    maxsurf=MAX(xsurf,ysurf);
    maxsurf=MAX(maxsurf,zsurf);

    xco = yco = zco = 0;

    for(n=1;n<=p->M10;++n)
    {
        xco += size_t(3)*size_t(a->subknoy[n]+a->subknoz[n] + 4);
        yco += size_t(3)*size_t(a->subknox[n]+a->subknoz[n] + 4);
        zco += size_t(3)*size_t(a->subknox[n]+a->subknoy[n] + 4);
    }

    ddout<<endl;
    ddout<<"xsurf: "<<xsurf<<"  ysurf: "<<ysurf<<"  zsurf: "<<zsurf<<endl;
    ddout<<"xco: "<<xco<<"  yco: "<<yco<<"  zco: "<<zco<<endl<<endl;


    a->para1sf.allocate(xsurf,3);
    a->para2sf.allocate(ysurf,3);
    a->para3sf.allocate(ysurf,3);
    a->para4sf.allocate(xsurf,3);
    a->para5sf.allocate(zsurf,3);
    a->para6sf.allocate(zsurf,3);


    a->para1co.allocate(xco,7);   // cols 5,6 written in decomp_surfco and read in print_grid
    a->para2co.allocate(yco,7);   // cols 5,6 written in decomp_surfco and read in print_grid
    a->para3co.allocate(yco,7);   // cols 5,6 written in decomp_surfco and read in print_grid
    a->para4co.allocate(xco,7);   // cols 5,6 written in decomp_surfco and read in print_grid
    a->para5co.allocate(zco,7);   // cols 5,6 written in decomp_surfco and read in print_grid
    a->para6co.allocate(zco,7);   // cols 5,6 written in decomp_surfco and read in print_grid

    a->periodicX.assign(size_t(p->M10)+1,{0,0,0,0,0,0});


    // Slice
    a->paraslice1sf.allocate(xsurf,2);
    a->paraslice2sf.allocate(ysurf,2);
    a->paraslice3sf.allocate(ysurf,2);
    a->paraslice4sf.allocate(xsurf,2);

    a->paracoslice1sf.allocate(xco,4);
    a->paracoslice2sf.allocate(yco,4);
    a->paracoslice3sf.allocate(yco,4);
    a->paracoslice4sf.allocate(xco,4);
}
