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

#include "dive.h"

// solid, topo and their distances are allocated only with S and T entities (allocate_entities, after
// driver::logic counted them); without them 20 bytes per cell less, and solid_at gives the solid values
dive::dive(lexer* p) : flag(p),
                    solid(p,false),topo(p,false),
                    solid_dist(p,false),topo_dist(p,false),
                    topobed(p),solidbed(p),
                    bedlevel(p),geobed(p),dataset(p,p->D10>0),
                    zstl_min(p,false),zstl_max(p,false),
                    flagslice(p),subslice(p)
{
    p->Darray(xorig,p->M10+10);
    p->Darray(yorig,p->M10+10);
    p->Darray(zorig,p->M10+10);

    p->Iarray(xnode,p->M10+10);
    p->Iarray(ynode,p->M10+10);
    p->Iarray(znode,p->M10+10);

    knox=p->knox;
    knoy=p->knoy;
    knoz=p->knoz;

    maxknox=0;
    maxknox=MAX(maxknox,p->knox);
    maxknox=MAX(maxknox,p->knoy);
    maxknox=MAX(maxknox,p->knoz);

    p->Iarray(subknox,p->M10+1);
    p->Iarray(subknoy,p->M10+1);
    p->Iarray(subknoz,p->M10+1);

    incount=0;
    utcount=0;
    fsfcount=0;
    surfcount=0;
    surfcount_solid=0;
    surfnum_solid=0;
    bedcount=0;

    para1count=0;
    para2count=0;
    para3count=0;
    para4count=0;
    para5count=0;
    para6count=0;

    paraco1count=paraco2count=paraco3count=paraco4count=paraco5count=paraco6count=0;
    paraslice1count=paraslice2count=paraslice3count=paraslice4count=0;
    paracoslice1count=paracoslice2count=paracoslice3count=paracoslice4count=0;

    for(int q=0;q<6;++q)
    periodicXall[q]=0;

    Iarray(mpi_index,p->M10+1);
    Iarray(mpi_edges,(p->M10+1)*6);


    // counters per subdomain (64 bit)
    const size_t nsub1 = size_t(p->M10)+1;
    in.assign(nsub1,0);
    ut.assign(nsub1,0);
    fsf.assign(nsub1,0);
    wall.assign(nsub1,0);
    bed.assign(nsub1,0);

    for(std::vector<long long> *v : {&para1,&para2,&para3,&para4,&para5,&para6,&paraco1,&paraco2,&paraco3,&paraco4,&paraco5,&paraco6,
                                     &paraslice1,&paraslice2,&paraslice3,&paraslice4,&paracoslice1,&paracoslice2,&paracoslice3,&paracoslice4})
    v->assign(nsub1,0);

    Iarray(nbpara1,p->M10+1);
    Iarray(nbpara2,p->M10+1);
    Iarray(nbpara3,p->M10+1);
    Iarray(nbpara4,p->M10+1);
    Iarray(nbpara5,p->M10+1);
    Iarray(nbpara6,p->M10+1);

    for(n=0;n<p->M10+1;n++)
    {
        nbpara1[n]=-1;
        nbpara2[n]=-1;
        nbpara3[n]=-1;
        nbpara4[n]=-1;
        nbpara5[n]=-1;
        nbpara6[n]=-1;
    }

//ibm
    maxsurf = (long long)knox*knoy + (long long)knox*knoz + (long long)knoy*knoz;


    i_dir=j_dir=k_dir=0;

    if(p->knox>1 || p->B5!=1)
    i_dir=1;

    if(p->knoy>1 || p->B5!=1)
    j_dir=1;

    if(p->knoz>1 || p->B5!=1)
    k_dir=1;
//object print




    Iarray(solid_gcb,p->M10+2);
    Iarray(topo_gcb,p->M10+2);

    Iarray(solid_gcbextra,p->M10+2);
    Iarray(topo_gcbextra,p->M10+2);
    Iarray(tot_gcbextra,p->M10+2);


    cout<<'.'<<endl;
}

dive::~dive()
{
}

void dive::allocate_entities(lexer *p)
{
    if(p->solid_count>0 || p->S1==1)
    {
        solid.allocate();
        solid_dist.allocate();
    }

    if(p->topo_count>0)
    {
        topo.allocate();
        topo_dist.allocate();
    }

    // the z range of the STL entities (ray_cast_z of the S and T entities)
    if(p->solid_count>0 || p->S1==1 || p->topo_count>0)
    {
        zstl_min.allocate();
        zstl_max.allocate();
    }
}
