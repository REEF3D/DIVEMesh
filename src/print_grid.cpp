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

#include"print_grid.h"
#include"lexer.h"
#include"dive.h"
#include"gridfile_v2.h"
#include<iostream>
#include<fstream>
#include<sys/stat.h>
#include<sys/types.h>
#include<iomanip>
#include<vector>
#include<cstring>
#include<span>
#include<algorithm>
#include<cstdint>
#include<climits>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

namespace
{
    // indices 0..num-1 grouped by a key 1..nsub; each group keeps ascending order. 64 bit: num and the
    // offsets can be above INT_MAX (1.7e9 surfaces for 14500 x 59500 columns); the indices are stored
    // in 32 bit while they fit (half the memory), else in 64 bit
    struct index_lists
    {
        std::vector<size_t> start;
        std::vector<uint32_t> idx32;
        std::vector<uint64_t> idx64;
        bool wide = false;

        template<class Key>
        void build(int nsub, long long num, Key key)
        {
            start.assign(nsub+2,0);

            for(long long q=0;q<num;++q)
            {
                const int n=key(q);
                if(n>=1 && n<=nsub)
                ++start[n+1];
            }

            for(int n=1;n<nsub+2;++n)
            start[n]+=start[n-1];

            wide = (num>(long long)UINT32_MAX);

            if(wide)
            idx64.resize(start[nsub+1]);
            else
            idx32.resize(start[nsub+1]);

            std::vector<size_t> pos(start.begin(),start.end());

            for(long long q=0;q<num;++q)
            {
                const int n=key(q);
                if(n>=1 && n<=nsub)
                {
                    if(wide)
                    idx64[pos[n]++]=uint64_t(q);
                    else
                    idx32[pos[n]++]=uint32_t(q);
                }
            }
        }

        // entry r of group n
        size_t item(int n, size_t r) const { return wide ? size_t(idx64[start[n]+r]) : size_t(idx32[start[n]+r]); }
        size_t size(int n) const { return start[n+1]-start[n]; }
    };

    struct subdomain_lists
    {
        index_lists surf;
        index_lists para[6], paraco[6];
        index_lists paraslice[4], paracoslice[4];
    };

    // a count into an int32 slot of the HEAD/GHED lists: clamped at INT_MAX, the count of record is the
    // int64 row count of the table section (gridfile_v2.h)
    inline int head_count(long long v)
    {
        return v>(long long)INT_MAX ? INT_MAX : int(v);
    }
}

print_grid::print_grid(lexer* p)
{
    mkdir("./DIVEMesh_Grid",0777);
}

void print_grid::start(lexer* p,dive* a)
{
    if(p->G41==1 && p->G10>0)
        print_bottom(p,a);

    cout<<"printing ";

    int write_errors=0;

    // entries of every surface list, sorted by subdomain (stable, keeps the original order)
    // (only for the files per rank: not with M 50 1)
    const int nsub = a->mx*a->my*a->mz;
    const bool rankfiles = (p->M50!=1);
    subdomain_lists bk;

    if(rankfiles)
    bk.surf.build(nsub,a->surfcount,[&](long long q){return a->subgrid(a->surf[q][0],a->surf[q][1],a->surf[q][2]);});

    const int_table *parasf[6] = {&a->para1sf,&a->para2sf,&a->para3sf,&a->para4sf,&a->para5sf,&a->para6sf};
    const int_table *paraco[6] = {&a->para1co,&a->para2co,&a->para3co,&a->para4co,&a->para5co,&a->para6co};
    const long long paracount[6] = {a->para1count,a->para2count,a->para3count,a->para4count,a->para5count,a->para6count};
    const long long paracocount[6] = {a->paraco1count,a->paraco2count,a->paraco3count,a->paraco4count,a->paraco5count,a->paraco6count};

    for(int d=0;d<6 && rankfiles;++d)
    {
        const int_table &sf=*parasf[d], &co=*paraco[d];
        bk.para[d].build(nsub,paracount[d],[&](long long q){return a->subgrid(sf[q][0],sf[q][1],sf[q][2]);});
        bk.paraco[d].build(nsub,paracocount[d],[&](long long q){return co[q][3];});
    }

    const int_table *paraslicesf[4] = {&a->paraslice1sf,&a->paraslice2sf,&a->paraslice3sf,&a->paraslice4sf};
    const int_table *paracoslicesf[4] = {&a->paracoslice1sf,&a->paracoslice2sf,&a->paracoslice3sf,&a->paracoslice4sf};
    const long long paraslicecount[4] = {a->paraslice1count,a->paraslice2count,a->paraslice3count,a->paraslice4count};
    const long long paracoslicecount[4] = {a->paracoslice1count,a->paracoslice2count,a->paracoslice3count,a->paracoslice4count};

    for(int d=0;d<4 && rankfiles;++d)
    {
        const int_table &sf=*paraslicesf[d], &co=*paracoslicesf[d];
        bk.paraslice[d].build(nsub,paraslicecount[d],[&](long long q){return a->subslice(sf[q][0],sf[q][1]);});
        bk.paracoslice[d].build(nsub,paracoslicecount[d],[&](long long q){return co[q][2];});
    }


    // ---------------------------------------------------------------------------------------------------------------------
    // GEOMETRY: S/T entities for REEF3D, one file for all ranks

    {
        const int geodat = (p->G10>0) ? ((p->G9==2) ? geo_export::role_solid : geo_export::role_topo) : 0;

        if(!a->gex.write(p,"DIVEMesh_Grid/grid-geometry.dat",p->solidprint,p->topoprint,geodat))
        {
            cout<<endl<<"!!! could not write DIVEMesh_Grid/grid-geometry.dat !!!"<<endl;
            ++write_errors;
        }
    }

    // -----------------------------------------------------------------------------------------------------------------
    // M 50 1, 2: one global grid file, REEF3D decomposes (REEF3D M 40, dmpart)
    if(p->M50>=1)
    {
        if(!print_global(p,a))
        {
            cout<<endl<<"!!! could not write DIVEMesh_Grid/grid-global.dat !!!"<<endl;
            ++write_errors;
        }
    }

    // M 50 1: no grid files per rank
    const int amax = (p->M50==1) ? 0 : a->mx;

    #pragma omp parallel for collapse(3) schedule(dynamic)
    for(int aa=1;aa<=amax;++aa)
    for(int bb=1;bb<=a->my;++bb)
    for(int cc=1;cc<=a->mz;++cc)
    {
        int i = 0;
        int j = 0;
        int k = 0;
        const int count = ((aa-1)*a->my + (bb-1))*a->mz + cc;

        const int i0 = a->xnode[aa-1], i1 = a->xnode[aa];
        const int j0 = a->ynode[bb-1], j1 = a->ynode[bb];
        const int k0 = a->znode[cc-1], k1 = a->znode[cc];
        const int ni = i1-i0, nj = j1-j0, nk = k1-k0;

        gridv2::writer w;
        size_t pos;

        w.buf.reserve(size_t(ni+nj+nk+6*marge+3)*sizeof(double) + size_t(ni)*size_t(nj)*4*sizeof(double) + 65536);

        w.start(gridv2::magic_grid);

        // -------------------------------------------------------------------------------------------------------------
        // HEAD
        pos = w.begin("HEAD");

        const int nint = 62;
        w.put_int(nint);

        w.put_int(p->M10);

        w.put_int(a->subknox[count]);
        w.put_int(a->subknoy[count]);
        w.put_int(a->subknoz[count]);

        w.put_int(a->knox);
        w.put_int(a->knoy);
        w.put_int(a->knoz);

        w.put_int(i0);
        w.put_int(j0);
        w.put_int(k0);

        w.put_int(head_count((long long)bk.surf.size(count)));     // boundary surfaces incl. plates (wall[] counts no plate surfaces)

        w.put_int(head_count(a->para1[count]));
        w.put_int(head_count(a->para2[count]));
        w.put_int(head_count(a->para3[count]));
        w.put_int(head_count(a->para4[count]));
        w.put_int(head_count(a->para5[count]));
        w.put_int(head_count(a->para6[count]));

        w.put_int(head_count(a->paraco1[count]));
        w.put_int(head_count(a->paraco2[count]));
        w.put_int(head_count(a->paraco3[count]));
        w.put_int(head_count(a->paraco4[count]));
        w.put_int(head_count(a->paraco5[count]));
        w.put_int(head_count(a->paraco6[count]));

        w.put_int(head_count(a->paraslice1[count]));
        w.put_int(head_count(a->paraslice2[count]));
        w.put_int(head_count(a->paraslice3[count]));
        w.put_int(head_count(a->paraslice4[count]));

        w.put_int(head_count(a->paracoslice1[count]));
        w.put_int(head_count(a->paracoslice2[count]));
        w.put_int(head_count(a->paracoslice3[count]));
        w.put_int(head_count(a->paracoslice4[count]));

        w.put_int(a->nbpara1[count]);
        w.put_int(a->nbpara2[count]);
        w.put_int(a->nbpara3[count]);
        w.put_int(a->nbpara4[count]);
        w.put_int(a->nbpara5[count]);
        w.put_int(a->nbpara6[count]);

        w.put_int(a->mx);
        w.put_int(a->my);
        w.put_int(a->mz);

        w.put_int(p->C11);
        w.put_int(p->C12);
        w.put_int(p->C13);
        w.put_int(p->C14);
        w.put_int(p->C15);
        w.put_int(p->C16);

        w.put_int(p->C21);
        w.put_int(p->C22);
        w.put_int(p->C23);

        w.put_int(head_count(a->periodicX[count][0]));
        w.put_int(head_count(a->periodicX[count][1]));
        w.put_int(head_count(a->periodicX[count][2]));
        w.put_int(head_count(a->periodicX[count][3]));
        w.put_int(head_count(a->periodicX[count][4]));
        w.put_int(head_count(a->periodicX[count][5]));

        w.put_int(a->i_dir);
        w.put_int(a->j_dir);
        w.put_int(a->k_dir);

        w.put_int(p->D10);
        w.put_int(p->B6);           // CMS
        w.put_int(marge);           // node margin of the NODE section
        w.put_int(count);           // rank+1

        const int ndbl = 22;
        w.put_int(ndbl);

        w.put_double(p->DXM);

        w.put_double(p->DR);
        w.put_double(p->DS);
        w.put_double(p->DT);

        w.put_double(a->xorig[aa-1]);
        w.put_double(a->yorig[bb-1]);
        w.put_double(a->zorig[cc-1]);
        w.put_double(a->xorig[aa]);
        w.put_double(a->yorig[bb]);
        w.put_double(a->zorig[cc]);

        w.put_double(p->xmin);
        w.put_double(p->ymin);
        w.put_double(p->zmin);
        w.put_double(p->xmax);
        w.put_double(p->ymax);
        w.put_double(p->zmax);

        w.put_double(p->global_orig_x);
        w.put_double(p->global_orig_y);
        w.put_double(p->alpha_grid);

        w.put_double(0.0);          // reserved
        w.put_double(0.0);          // reserved
        w.put_double(0.0);          // reserved

        w.end(pos);

        // -------------------------------------------------------------------------------------------------------------
        // FLAG
        pos = w.begin("FLAG");

        w.put_rle(size_t(ni)*size_t(nj)*size_t(nk),[&](size_t q)
        {
            const int ii = int(q/(size_t(nj)*size_t(nk)));
            const int jj = int((q/size_t(nk))%size_t(nj));
            const int kk = int(q%size_t(nk));
            return a->flag(i0+ii,j0+jj,k0+kk);
        });

        w.end(pos);

        // -------------------------------------------------------------------------------------------------------------
        // NODE
        pos = w.begin("NODE");

        SNODEILOOP
        w.put_double(p->XN[IP]);

        SNODEJLOOP
        w.put_double(p->YN[JP]);

        SNODEKLOOP
        w.put_double(p->ZN[KP]);

        w.end(pos);

        // -------------------------------------------------------------------------------------------------------------
        // SURF: all boundary surfaces of the subdomain, including the plate surfaces
        pos = w.begin("SURF");

        {
            const index_lists &lst = bk.surf;

            w.put_table((long long)lst.size(count),5,[&](long long r, int c){return a->surf[lst.item(count,r)][c] - (c==0 ? i0 : (c==1 ? j0 : (c==2 ? k0 : 0)));});
        }

        w.end(pos);

        // -------------------------------------------------------------------------------------------------------------
        // PARA
        pos = w.begin("PARA");

        for(int d=0;d<6;++d)
        {
            const int_table &sf=*parasf[d];
            const index_lists &lst = bk.para[d];

            w.put_table((long long)lst.size(count),3,[&](long long r, int c){return sf[lst.item(count,r)][c] - (c==0 ? i0 : (c==1 ? j0 : k0));});
        }

        w.end(pos);

        // PACO
        pos = w.begin("PACO");

        for(int d=0;d<6;++d)
        {
            const int_table &co=*paraco[d];
            const index_lists &lst = bk.paraco[d];

            w.put_table((long long)lst.size(count),3,[&](long long r, int c){return co[lst.item(count,r)][c] - (c==0 ? i0 : (c==1 ? j0 : k0));});
        }

        w.end(pos);

        // -------------------------------------------------------------------------------------------------------------
        // SLFL: the columns of the subdomain (every subdomain, also above the bottom layer)
        pos = w.begin("SLFL");

        w.put_rle(size_t(ni)*size_t(nj),[&](size_t q)
        {
            return a->flagslice(i0+int(q/size_t(nj)),j0+int(q%size_t(nj)));
        });

        w.end(pos);

        // SLPA
        pos = w.begin("SLPA");

        for(int d=0;d<4;++d)
        {
            const int_table &sf=*paraslicesf[d];
            const index_lists &lst = bk.paraslice[d];

            w.put_table((long long)lst.size(count),2,[&](long long r, int c){return sf[lst.item(count,r)][c] - (c==0 ? i0 : j0);});
        }

        w.end(pos);

        // SLPC
        pos = w.begin("SLPC");

        for(int d=0;d<4;++d)
        {
            const int_table &co=*paracoslicesf[d];
            const index_lists &lst = bk.paracoslice[d];

            w.put_table((long long)lst.size(count),2,[&](long long r, int c){return co[lst.item(count,r)][c] - (c==0 ? i0 : j0);});
        }

        w.end(pos);

        // -------------------------------------------------------------------------------------------------------------
        // GEOB: geodat bed level
        if(p->G10>0)
        {
            pos = w.begin("GEOB");

            for(i=i0;i<i1;++i)
            for(j=j0;j<j1;++j)
            w.put_double(a->geobed(i,j));

            w.end(pos);
        }

        // DATA: interpolated data
        if(p->D10>0)
        {
            pos = w.begin("DATA");

            for(i=i0;i<i1;++i)
            for(j=j0;j<j1;++j)
            w.put_double(a->dataset(i,j));

            w.end(pos);
        }

        w.finish();

        char name[100];
        const int padding = 6;
        snprintf(name,sizeof(name),"DIVEMesh_Grid/grid-%0*i.dat",padding,count);

        FILE* file = fopen(name, "wb");
        bool ok = (file!=nullptr);
        if(ok)
        {
            setvbuf(file, nullptr, _IOFBF, 131072);
            ok = (fwrite(w.buf.data(), w.buf.size(), 1, file)==1);
            ok = (fclose(file)==0) && ok;
        }

        if(!ok)
        {
            #pragma omp critical
            {
                cout<<endl<<"!!! could not write "<<name<<" !!!"<<endl;
                ++write_errors;
            }
        }

        #pragma omp critical
        {
            cout<<".";
        }
    }

    if(write_errors>0)
    {
        cout<<endl<<"!!! "<<write_errors<<" grid file(s) could not be written !!!"<<endl<<endl;
        exit(1);
    }

    cout<<"\nprinting complete\n"
        <<"__________________________________________\n"<<endl;
}

// DIVEMesh_Grid/grid-global.dat: everything REEF3D needs to decompose the grid itself (gridfile_v2.h)
bool print_grid::print_global(lexer* p, dive* a)
{
    gridv2::writer w;
    size_t pos;

    const int xma=a->xma, yma=a->yma, zma=a->zma;
    const int NI=a->knox+2*xma, NJ=a->knoy+2*yma, NK=a->knoz+2*zma;

    // written to the file while it is built (tens of GB for large grids)
    FILE* file = fopen("DIVEMesh_Grid/grid-global.dat","wb");
    if(file==nullptr)
    return false;

    w.buf.reserve(size_t(1)<<20);
    w.open_sink(file);
    w.start(gridv2::magic_glob);

    // GHED
    pos = w.begin("GHED");
    {
        const int iv[] = {a->knox, a->knoy, a->knoz, xma, yma, zma, marge,
                          p->C11, p->C12, p->C13, p->C14, p->C15, p->C16, p->C21, p->C22, p->C23,
                          a->i_dir, a->j_dir, a->k_dir, p->D10, p->B6, (p->G10>0 ? 1 : 0),
                          p->M11, p->M12, p->M13, p->M20, p->M30_x, p->M30_y, p->M30_z, p->M34, p->M35, p->M10,
                          head_count(a->surfcount)};
        const int nint = int(sizeof(iv)/sizeof(int));
        w.put_int(nint);
        for(int q=0;q<nint;++q)
        w.put_int(iv[q]);

        const double dv[] = {p->DXM, p->DR, p->DS, p->DT, p->xmin, p->ymin, p->zmin, p->xmax, p->ymax, p->zmax,
                             p->global_orig_x, p->global_orig_y, p->alpha_grid, p->M21, p->M41, p->M45};
        const int ndbl = int(sizeof(dv)/sizeof(double));
        w.put_int(ndbl);
        for(int q=0;q<ndbl;++q)
        w.put_double(dv[q]);
    }
    w.end(pos);

    // GFLG, GSOL: cells with the margins, i-j-k
    auto cell3 = [&](size_t q, int &ii, int &jj, int &kk)
    {
        ii = int(q/(size_t(NJ)*size_t(NK))) - xma;
        jj = int((q/size_t(NK))%size_t(NJ)) - yma;
        kk = int(q%size_t(NK)) - zma;
    };

    pos = w.begin("GFLG");
    w.put_rle(size_t(NI)*size_t(NJ)*size_t(NK),[&](size_t q){int ii,jj,kk; cell3(q,ii,jj,kk); return a->flag(ii,jj,kk);});
    w.end(pos);

    pos = w.begin("GSOL");
    w.put_rle(size_t(NI)*size_t(NJ)*size_t(NK),[&](size_t q){int ii,jj,kk; cell3(q,ii,jj,kk); return a->solid_at(ii,jj,kk);});
    w.end(pos);

    // GSLF: columns with the margins, i-j
    pos = w.begin("GSLF");
    w.put_rle(size_t(NI)*size_t(NJ),[&](size_t q){return a->flagslice(int(q/size_t(NJ))-xma,int(q%size_t(NJ))-yma);});
    w.end(pos);

    // NODE
    pos = w.begin("NODE");
    for(int q=0;q<a->knox+1+2*marge;++q)
    w.put_double(p->XN[q]);
    for(int q=0;q<a->knoy+1+2*marge;++q)
    w.put_double(p->YN[q]);
    for(int q=0;q<a->knoz+1+2*marge;++q)
    w.put_double(p->ZN[q]);
    w.end(pos);

    // SURF: all boundary surfaces, global indices, in their order
    pos = w.begin("SURF");
    w.put_table((long long)a->surfcount,5,[&](long long r, int c){return a->surf[r][c];});
    w.end(pos);

    // MANP: manual partition (M 20 4)
    if(p->M20==4)
    {
        pos = w.begin("MANP");
        for(int q=0;q<p->M30_x-1;++q) w.put_int(p->M31[q]);
        for(int q=0;q<p->M30_y-1;++q) w.put_int(p->M32[q]);
        for(int q=0;q<p->M30_z-1;++q) w.put_int(p->M33[q]);
        w.end(pos);
    }

    // WBOX: weight boxes (M 20 5)
    if(p->M34>0)
    {
        pos = w.begin("WBOX");
        for(int b=0;b<p->M34;++b)
        {
            w.put_double(p->M34_xs[b]); w.put_double(p->M34_xe[b]);
            w.put_double(p->M34_ys[b]); w.put_double(p->M34_ye[b]);
            w.put_double(p->M34_zs[b]); w.put_double(p->M34_ze[b]);
            w.put_double(p->M34_f[b]);
        }
        w.end(pos);
    }

    // GEOB, DATA: all columns
    if(p->G10>0)
    {
        pos = w.begin("GEOB");
        for(int ii=0;ii<a->knox;++ii)
        for(int jj=0;jj<a->knoy;++jj)
        w.put_double(a->geobed(ii,jj));
        w.end(pos);
    }

    if(p->D10>0)
    {
        pos = w.begin("DATA");
        for(int ii=0;ii<a->knox;++ii)
        for(int jj=0;jj<a->knoy;++jj)
        w.put_double(a->dataset(ii,jj));
        w.end(pos);
    }

    w.finish();

    bool ok = w.close_sink();
    ok = (fclose(file)==0) && ok;

    if(ok)
    cout<<" global grid file (M 50 "<<p->M50<<") ";
    return ok;
}
