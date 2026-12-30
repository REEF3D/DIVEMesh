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

#include"intfield.h"
#include"lexer.h"

intfield::intfield(lexer *p)
{
    ni = size_t(p->knox+2*xma);
    nj = size_t(p->knoy+2*yma);
    nk = size_t(p->knoz+2*zma);
    feld.assign(ni*nj*nk, 0);
}

intfield::intfield(lexer *p, bool alloc)
{
    ni = size_t(p->knox+2*xma);
    nj = size_t(p->knoy+2*yma);
    nk = size_t(p->knoz+2*zma);

    if(alloc)
    feld.assign(ni*nj*nk, 0);
}

void intfield::allocate()
{
    if(feld.empty())
    feld.assign(ni*nj*nk, 0);
}

flagfield::flagfield(lexer *p)
{
    nj = size_t(p->knoy+2*yma);
    nk = size_t(p->knoz+2*zma);
    feld.assign(size_t(p->knox+2*xma)*nj*nk, 0);
}
