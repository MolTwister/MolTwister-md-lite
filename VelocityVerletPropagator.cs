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

using System.Numerics;

namespace mdsim;

public class VelocityVerletPropagator
{
    public VelocityVerletPropagator()
    {
    }

    public static (Vector3 r, Vector3 v) PropagateBeforeForceEval(Vector3 r, Vector3 v, float m, Vector3 F, float dt)
    {
        const float convToAngstrom = 1.0E7f / 1.67f; // 1 u = 1.67E-27 kg

        //////////////////////////
        // The velocity Verlet algorithm
        // [v] = Angstrom / fs
        // [r] = Angstrom
        // [m] = Atomic units
        // [F] = N = J/m
        // [dt] = fs
        //////////////////////////
        float mInv = 1.0f / m;
        float dt2 = dt*dt;
        Vector3 rr = r + v*dt + F*(0.5f*mInv*dt2)*convToAngstrom;
        Vector3 vv = v + 0.5f*F*(mInv*dt)*convToAngstrom;
        return (rr, vv);
    }

    public static (Vector3 r, Vector3 v) PropagateAfterForceEval(Vector3 r, Vector3 v, float m, Vector3 F, float dt)
    {
        const float convToAngstrom = 1.0E7f / 1.67f; // 1 u = 1.67E-27 kg

        //////////////////////////
        // The velocity Verlet algorithm
        // [v] = Angstrom / fs
        // [r] = Angstrom
        // [m] = Atomic units
        // [F] = N = J/m
        // [dt] = fs
        //////////////////////////
        float mInv = 1.0f / m;
        Vector3 vv = v + 0.5f*F*(mInv*dt)*convToAngstrom;
        return (r, vv);
    }
}