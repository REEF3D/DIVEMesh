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

#ifndef FIELD2D_H_
#define FIELD2D_H_

#include"increment.h"
#include<vector>

class lexer;

class field2d : public increment
{
public:
    field2d(lexer*);
    field2d(lexer*, bool alloc);    // alloc false: allocated later with allocate(), only when it is used
    field2d(const field2d&) = delete;
    field2d& operator=(const field2d&) = delete;

    inline double& operator()(int ii, int jj)
    {
        return feld[(size_t)(ii+xma)*nj + (size_t)(jj+yma)];
    };

    void allocate();
    bool allocated() const { return !feld.empty(); }

private:
    // contiguous storage, index (i,j,k) -> ((i+xma)*nj + j+yma)*nk + k+zma
    size_t ni, nj;
    std::vector<double> feld;
};

#endif
