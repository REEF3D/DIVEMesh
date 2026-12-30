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

#ifndef INTFIELD_H_
#define INTFIELD_H_

#include"increment.h"
#include<vector>
#include<cstdint>

class lexer;

class intfield : public increment
{
public:
    intfield(lexer*);
    intfield(lexer*, bool alloc);      // alloc false: allocated later with allocate(), only when it is used
    intfield(const intfield&) = delete;
    intfield& operator=(const intfield&) = delete;

    inline int& operator()(int ii, int jj, int kk)
    {
        return feld[((size_t)(ii+xma)*nj + (size_t)(jj+yma))*nk + (size_t)(kk+zma)];
    };

    void allocate();
    bool allocated() const { return !feld.empty(); }

private:
    // contiguous storage, index (i,j,k) -> ((i+xma)*nj + j+yma)*nk + k+zma
    size_t ni, nj, nk;
    std::vector<int> feld;
};

// the cell flags of dive (boundary condition codes, |value| < 32768): 16 bit, half the memory of intfield
class flagfield : public increment
{
public:
    flagfield(lexer*);
    flagfield(const flagfield&) = delete;
    flagfield& operator=(const flagfield&) = delete;

    inline int16_t& operator()(int ii, int jj, int kk)
    {
        return feld[((size_t)(ii+xma)*nj + (size_t)(jj+yma))*nk + (size_t)(kk+zma)];
    };

private:
    size_t nj, nk;
    std::vector<int16_t> feld;
};

#endif
