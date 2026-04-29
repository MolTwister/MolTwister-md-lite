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

public class ForceField
{
    public ForceField()
    {
    }

    public void AddMass(string atom, double m)
    {
        masses_.Add((atom, m));
    }

    public void AddCoulomb(string atom, double q)
    {
        coulomb_.Add((atom, q));
    }

    public void AddHarmonicBond(string atom1, string atom2, double k, double r0)
    {
        harmonicBonds_.Add((atom1, atom2, k, r0));
    }

    public void AddHarmonicAngle(string atom1, string atom2, string atom3, double k, double theta0)
    {
        harmonicAngles_.Add((atom1, atom2, atom3, k, theta0));
    }

    public void AddLennardJones(string atom1, string atom2, double epsilon, double sigma)
    {
        lennardJones_.Add((atom1, atom2, epsilon, sigma));
    }

    private double FindMass(string atom)
    {
        var hit = masses_.Find(v => v.atom == atom);
        return hit.m;
    }

    private double? FindCoulomb(string atom)
    {
        var hit = coulomb_.Find(v => v.atom == atom);
        if(hit.atom == "") return null;
        return hit.q;
    }

    private (double, double)? FindHarmonicBond(string atom1, string atom2)
    {
        var hit = harmonicBonds_.Find(v => (v.atom1 == atom1 && v.atom2 == atom2) || (v.atom1 == atom2 && v.atom2 == atom1));
        if(hit.atom1 == "" || hit.atom2 == "") return null;
        return (hit.k, hit.r0);
    }

    private (double, double)? FindHarmonicAngle(string atom1, string atom2, string atom3)
    {
        var hit = harmonicAngles_.Find(v => (v.atom1 == atom1 && v.atom2 == atom2 && v.atom3 == atom3) 
                                         || (v.atom1 == atom3 && v.atom2 == atom2 && v.atom3 == atom1));
        if(hit.atom1 == "" || hit.atom2 == "" || hit.atom3 == "") return null;
        return (hit.k, hit.theta0);
    }

    private (double, double)? FindLennardJones(string atom1, string atom2)
    {
        var hit = lennardJones_.Find(v => (v.atom1 == atom1 && v.atom2 == atom2) || (v.atom1 == atom2 && v.atom2 == atom1));
        if(hit.atom1 == "" || hit.atom2 == "") return null;
        return (hit.epsilon, hit.sigma);
    }

    public ForceFieldMatrix GenForceFieldMatrix()
    {
        var atomToIndex = GenAtomToIndexDict();
        var forceFieldMatrix = new ForceFieldMatrix();

        // Mass matrix
        for(int i=0; i<atomToIndex.Count; i++)
        {
            forceFieldMatrix.massMatrix_.Add(0.0);
        }
        foreach(var keyValuePair in atomToIndex)
        {
            forceFieldMatrix.massMatrix_[keyValuePair.Value] = FindMass(keyValuePair.Key);
        }

        // Coulomb matrix
        for(int i=0; i<atomToIndex.Count; i++)
        {
            forceFieldMatrix.colulombMatrix_.Add(0.0);
        }
        foreach(var keyValuePair in atomToIndex)
        {
            forceFieldMatrix.colulombMatrix_[keyValuePair.Value] = FindCoulomb(keyValuePair.Key);
        }

        // Harmonic bond matrix
        for(int i=0; i<atomToIndex.Count; i++)
        {
            var list = new List<(double k, double r0)?>();
            for(int j=0; j<atomToIndex.Count; j++)
            {
                list.Add((0.0, 0.0));
            }
            forceFieldMatrix.harmonicBondMatrix_.Add(list);
        }
        foreach(var keyValuePairI in atomToIndex)
        {
            foreach(var keyValuePairJ in atomToIndex)
            {
                forceFieldMatrix.harmonicBondMatrix_[keyValuePairI.Value][keyValuePairJ.Value] = FindHarmonicBond(keyValuePairI.Key, keyValuePairJ.Key);
            }
        }

        // Harmonic angle matrix
        for(int i=0; i<atomToIndex.Count; i++)
        {
            var listI = new List<List<(double k, double theta0)?>>();
            for(int j=0; j<atomToIndex.Count; j++)
            {
                var listJ = new List<(double k, double theta0)?>();
                for(int k=0; k<atomToIndex.Count; k++)
                {
                    listJ.Add((0.0, 0.0));
                }
                listI.Add(listJ);
            }
            forceFieldMatrix.harmonicAngleMatrix_.Add(listI);
        }
        foreach(var keyValuePairI in atomToIndex)
        {
            foreach(var keyValuePairJ in atomToIndex)
            {
                foreach(var keyValuePairK in atomToIndex)
                {
                    forceFieldMatrix.harmonicAngleMatrix_[keyValuePairI.Value][keyValuePairJ.Value][keyValuePairK.Value] = FindHarmonicAngle(keyValuePairI.Key, keyValuePairJ.Key, keyValuePairK.Key);
                }
            }
        }

        // Lennard-Jones matrix
        for(int i=0; i<atomToIndex.Count; i++)
        {
            var list = new List<(double epsilon, double sigma)?>();
            for(int j=0; j<atomToIndex.Count; j++)
            {
                list.Add((0.0, 0.0));
            }
            forceFieldMatrix.lennardJonesMatrix_.Add(list);
        }
        foreach(var keyValuePairI in atomToIndex)
        {
            foreach(var keyValuePairJ in atomToIndex)
            {
                forceFieldMatrix.lennardJonesMatrix_[keyValuePairI.Value][keyValuePairJ.Value] = FindLennardJones(keyValuePairI.Key, keyValuePairJ.Key);
            }
        }

        return forceFieldMatrix;
    }

    public Dictionary<string, int> GenAtomToIndexDict()
    {
        var dict = new Dictionary<string, int>();
        for(int i=0; i<masses_.Count; i++)
        {
            dict.Add(masses_[i].atom, i);
        }

        return dict;
    }

    private List<(string atom, double m)> masses_ = [];
    private List<(string atom, double q)> coulomb_ = [];
    private List<(string atom1, string atom2, double k, double r0)> harmonicBonds_ = [];
    private List<(string atom1, string atom2, string atom3, double k, double theta0)> harmonicAngles_ = [];
    private List<(string atom1, string atom2, double epsilon, double sigma)> lennardJones_ = [];
}