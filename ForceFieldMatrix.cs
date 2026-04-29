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

public class ForceFieldMatrix
{
    public List<double> massMatrix_ = [];
    public List<double?> colulombMatrix_ = [];
    public List<List<(double k, double r0)?>> harmonicBondMatrix_ = [];
    public List<List<List<(double k, double theta0)?>>> harmonicAngleMatrix_ = [];
    public List<List<(double epsilon, double sigma)?>> lennardJonesMatrix_ = [];
}