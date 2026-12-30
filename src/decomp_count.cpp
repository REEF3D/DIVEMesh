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

void decomp::surfcount(lexer* p,dive* a)
{
    for(long long q=0;q<a->para1count;++q)
    {
        n=a->subgrid(a->para1sf[q][0],a->para1sf[q][1],a->para1sf[q][2]);
        a->para1[n]++;
    }

    for(long long q=0;q<a->para2count;++q)
    {
        n=a->subgrid(a->para2sf[q][0],a->para2sf[q][1],a->para2sf[q][2]);
        a->para2[n]++;
    }

    for(long long q=0;q<a->para3count;++q)
    {
        n=a->subgrid(a->para3sf[q][0],a->para3sf[q][1],a->para3sf[q][2]);
        a->para3[n]++;
    }

    for(long long q=0;q<a->para4count;++q)
    {
        n=a->subgrid(a->para4sf[q][0],a->para4sf[q][1],a->para4sf[q][2]);
        a->para4[n]++;
    }

    for(long long q=0;q<a->para5count;++q)
    {
        n=a->subgrid(a->para5sf[q][0],a->para5sf[q][1],a->para5sf[q][2]);
        a->para5[n]++;
    }

    for(long long q=0;q<a->para6count;++q)
    {
        n=a->subgrid(a->para6sf[q][0],a->para6sf[q][1],a->para6sf[q][2]);
        a->para6[n]++;
    }
}

void decomp::slicesurfcount(lexer* p,dive* a)
{
    for(long long q=0;q<a->paraslice1count;++q)
    {
        n=a->subslice(a->paraslice1sf[q][0],a->paraslice1sf[q][1]);
        a->paraslice1[n]++;
    }

    for(long long q=0;q<a->paraslice2count;++q)
    {
        n=a->subslice(a->paraslice2sf[q][0],a->paraslice2sf[q][1]);
        a->paraslice2[n]++;
    }

    for(long long q=0;q<a->paraslice3count;++q)
    {
        n=a->subslice(a->paraslice3sf[q][0],a->paraslice3sf[q][1]);
        a->paraslice3[n]++;
    }

    for(long long q=0;q<a->paraslice4count;++q)
    {
        n=a->subslice(a->paraslice4sf[q][0],a->paraslice4sf[q][1]);
        a->paraslice4[n]++;
    }
}

void decomp::slicecornercount(lexer* p,dive* a)
{
    for(long long q=0;q<a->paracoslice1count;++q)
    {
        n=a->paracoslice1sf[q][2];
        a->paracoslice1[n]++;
    }

    for(long long q=0;q<a->paracoslice2count;++q)
    {
        n=a->paracoslice2sf[q][2];
        a->paracoslice2[n]++;
    }

    for(long long q=0;q<a->paracoslice3count;++q)
    {
        n=a->paracoslice3sf[q][2];
        a->paracoslice3[n]++;
    }

    for(long long q=0;q<a->paracoslice4count;++q)
    {
        n=a->paracoslice4sf[q][2];
        a->paracoslice4[n]++;
    }
}

void decomp::cornercount(lexer* p,dive* a)
{

    for(long long q=0;q<a->paraco1count;++q)
    {
        n=a->para1co[q][3];
        a->paraco1[n]++;
    }

    for(long long q=0;q<a->paraco2count;++q)
    {
        n=a->para2co[q][3];
        a->paraco2[n]++;
    }

    for(long long q=0;q<a->paraco3count;++q)
    {
        n=a->para3co[q][3];
        a->paraco3[n]++;
    }

    for(long long q=0;q<a->paraco4count;++q)
    {
        n=a->para4co[q][3];
        a->paraco4[n]++;
    }

    for(long long q=0;q<a->paraco5count;++q)
    {
        n=a->para5co[q][3];
        a->paraco5[n]++;
    }

    for(long long q=0;q<a->paraco6count;++q)
    {
        n=a->para6co[q][3];
        a->paraco6[n]++;
    }
}
