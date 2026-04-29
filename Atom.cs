//
// Copyright (C) 2026 Richard Olsen.
// DO NOT ALTER OR REMOVE COPYRIGHT NOTICES OR THIS FILE HEADER.
//
// This file is part of MolTwister-md-lite.
//
// MolTwister-md-lite is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// MolTwister-md-lite is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with MolTwister-md-lite.  If not, see <https://www.gnu.org/licenses/>.
//

namespace mdsim;

using System.Numerics;

public class Atom
{
    public string atom_ = "";
    public Vector3 r_; // Angstrom
    public Vector3 v_; // Angstrom / fs
    public int atomTypeIndex_=-1;
    public List<int> bondedTo_=[];
    public List<(int, int, int)> associatedAngles_=[];
}