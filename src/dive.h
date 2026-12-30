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

#ifndef DIVE_H_
#define DIVE_H_

#include<iostream>
#include"lexer.h"
#include"field.h"
#include"intfield.h"
#include"increment.h"
#include"field2d.h"
#include"intfield2d.h"
#include"int_table.h"
#include"geo_export.h"
#include<vector>
#include<array>

using namespace std;

// the subdomain of a cell, (aa-1)*my*mz + (bb-1)*mz + cc, -1 outside the subdomains, 0 before the
// partition: from the partition planes (xnode, ynode, znode) instead of an int field of the whole grid
class subgrid_map : public increment
{
public:
    void set(int knox, int knoy, int knoz, int mx, int my, int mz, const int *xnode, const int *ynode, const int *znode)
    {
        si.assign(knox+2*xma,-1);
        sj.assign(knoy+2*yma,-1);
        sk.assign(knoz+2*zma,-1);

        for(int aa=1;aa<=mx;++aa)
        for(int i=xnode[aa-1];i<xnode[aa];++i)
        si[i+xma] = (aa-1)*my*mz;

        for(int bb=1;bb<=my;++bb)
        for(int j=ynode[bb-1];j<ynode[bb];++j)
        sj[j+yma] = (bb-1)*mz;

        for(int cc=1;cc<=mz;++cc)
        for(int k=znode[cc-1];k<znode[cc];++k)
        sk[k+zma] = cc;

        partitioned = true;
    }

    inline int operator()(int ii, int jj, int kk) const
    {
        if(!partitioned)
        return 0;

        const int a = si[ii+xma], b = sj[jj+yma], c = sk[kk+zma];

        return (a<0 || b<0 || c<0) ? -1 : a+b+c;
    }

    // the cell and its six face neighbours are in the same subdomain (no surface of the decomposition there)
    inline bool interior(int ii, int jj, int kk) const
    {
        if(!partitioned)
        return false;

        const int *x = &si[ii+xma], *y = &sj[jj+yma], *z = &sk[kk+zma];

        return x[-1]==x[0] && x[0]==x[1] && y[-1]==y[0] && y[0]==y[1] && z[-1]==z[0] && z[0]==z[1];
    }

private:
    std::vector<int> si,sj,sk;
    bool partitioned = false;
};

class dive : public increment, public resize_class
{
public:
    dive(lexer*);
    virtual ~dive();

    void allocate_entities(lexer*);

    flagfield flag;        // water/soC12/empty  +  which bc (16 bit)
    intfield solid,topo;
    field solid_dist,topo_dist;
    subgrid_map subgrid;   // the subdomain of every cell
    field2d topobed,solidbed;
    field2d bedlevel;      // combined bedlevel
    field2d geobed;        // geodat bed level, before the S/T entities
    field2d dataset;
    field2d zstl_min,zstl_max;
    intfield2d flagslice,subslice;

    geo_export gex;        // S/T geometry for REEF3D

    // the solid flag: of the field with S entities, else the value of initialize (1 in the domain, -10 outside)
    inline int solid_at(int ii, int jj, int kk)
    {
        if(solid.allocated())
        return solid(ii,jj,kk);

        return (ii>=0 && ii<knox && jj>=0 && jj<knoy && kk>=0 && kk<knoz) ? 1 : -10;
    }

    int knox,knoy,knoz;
    int maxknox;
    int incount,utcount,fsfcount,bedcount;
    long long surfcount,surfcount_solid,surfnum_solid;          // 64 bit: above INT_MAX for large grids (1.7e9 for 14500 x 59500 columns)
    int_table surf;                                             // boundary surfaces i j k side group, one block
    int **surf_solid;
    std::vector<long long> in,ut,fsf,bed,wall;                  // surface counter
    int *subknox,*subknoy,*subknoz;
    int i_dir,j_dir,k_dir;
    int *solid_gcbextra,*topo_gcbextra,*tot_gcbextra;

    //domain decomp
    int *mpx,*mpy,*mpz;                                         // possible subgrids in each directions
    int mx,my,mz;                                               // final subgrids in each direction

    double *xorig,*yorig,*zorig;                                // origin in [m] for each subgrid
    int *xnode,*ynode,*znode;                                   // origin of subgrids in ijk in large grid

    // counts of the surface tables: 64 bit (int_table rows are size_t)
    long long para1count,para2count,para3count,para4count,para5count,para6count;
    long long paraslice1count,paraslice2count,paraslice3count,paraslice4count;
    long long paracoslice1count,paracoslice2count,paracoslice3count,paracoslice4count;
    long long paraco1count,paraco2count,paraco3count,paraco4count,paraco5count,paraco6count;
    int_table para1sf,para2sf,para3sf,para4sf,para5sf,para6sf;
    int_table paraslice1sf,paraslice2sf,paraslice3sf,paraslice4sf;
    int_table para1co,para2co,para3co,para4co,para5co,para6co;
    int_table paracoslice1sf,paracoslice2sf,paracoslice3sf,paracoslice4sf;
    std::vector<long long> para1,para2,para3,para4,para5,para6;              // para surface counter per subdomain
    std::vector<long long> paraco1,paraco2,paraco3,paraco4,paraco5,paraco6;
    std::vector<long long> paraslice1,paraslice2,paraslice3,paraslice4;      // paraslice surface counter
    std::vector<long long> paracoslice1,paracoslice2,paracoslice3,paracoslice4;
    int *nbpara1,*nbpara2,*nbpara3,*nbpara4,*nbpara5,*nbpara6;  // neigbours for each subgrid

    int*** sgfield;

    std::vector<std::array<long long,6>> periodicX;
    long long periodicXall[6];

    //ibm
    long long maxsurf;
    int *mpi_index, *mpi_edges, mpi_edgenum;
    int *solid_gcb,*topo_gcb;



    // MG
    int ***paramg1,***paramg2,***paramg3,***paramg4,***paramg5,***paramg6;
    int *paramg1_count,*paramg2_count,*paramg3_count,*paramg4_count,*paramg5_count,*paramg6_count;
    int **paramgsub1,**paramgsub2,**paramgsub3,**paramgsub4,**paramgsub5,**paramgsub6;
    int maxcoarse,maxlevels;
    int *mgx,*mgy,*mgz;
    int **submgx,**submgy,**submgz;
    int **xoff,**yoff,**zoff;
    int *magx,*magy,*magz;
    int **submg;
};

#endif
