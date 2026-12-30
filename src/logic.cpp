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

#include"driver.h"
#include"driver_headers.h"

void driver::logic(lexer* p)
{
    p->solid_count = p->S10 + p->S12 + p->S11 + p->S32 + p->S33 + p->S37
            + p->S41 + p->S42 + p->S43
            + p->S51 + p->S52 + p->S53 + p->S54 + p->S61
            + p->S62 + p->S81 + p->S82 + p->S83 + p->S84 + p->S63 + p->S121 + p->S131 + p->S141
            + p->S201 + p->S202 + p->S203 + p->S300;
    p->topo_count = p->T10 + p->T11 + p->T32 + p->T33 + p->T37
            + p->T41 + p->T42 + p->T43
            + p->T51 + p->T52 + p->T53 + p->T54 + p->T61
            + p->T62 + p->T81 + p->T82 + p->T83 + p->T84 + p->T63 + p->T121 + p->T131 + p->T141
            + p->T201 + p->T202 + p->T203 + p->T300;

    // R 1 2, second pass: the logical box without geometry
    if(p->curv_box==1)
    p->solid_count = p->topo_count = 0;

    // the solid and topo fields of the S/T entities
    a->allocate_entities(p);

    pini = new initialize;

    pbc = new bc();
    psurf = new surface();
    pdd = new decomp();
    pprint = new print_grid(p);

    pvts = new print_vts(p);

    if(p->G10>0)
    pgeo = new geodat(p,a);

    pbed = new bedlevel(p,a);

    if(p->H10>0)
    phdc = new hdc(p,a);

    if(p->D10>0)
    pdata = new dataset(p,a);

    pslice = new slice(p,a);

    if(p->solid_count>0 || p->S1==1 || (p->G10>0&&p->G9==2))
    {
        psolid = new solid(p,a);
        p->solidprint=1;
    }

    if(p->topo_count>0 || (p->G10>0&&p->G9==1))
    {
        ptopo = new topo(p,a);
        p->topoprint=1;
    }

    cout<<"."<<endl;

    mainloop();
}
