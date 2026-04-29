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

using System.Diagnostics.CodeAnalysis;
using System.Numerics;
using System.Reflection;
using System.Runtime.InteropServices;
using System.Security;
using System.Security.Cryptography;
using Microsoft.VisualBasic;

public class Atoms
{
    public List<Atom> GetAtoms()
    {
        return atoms_;
    }

    public void LoadWaterSystemFromXYZFile(string xyzFilePath)
    {
        Console.WriteLine($"Loading atoms from file {xyzFilePath}...");
        var xyzFileReader = new XYZFileReader(xyzFilePath);

        List<(string atomType, Vector3 pos)>? record = xyzFileReader.ReadNextRecord();
        if(!((record != null) && (record.Count > 0))) return;

        var rnd = new Random();
        atoms_.RemoveAll(x => true);
        foreach(var (atomType, pos) in record)
        {
            // Generate an initial velocity for the molecule (i.e., O and both H get same velovity)
            const int Nmax = 10000;
            int rx = rnd.Next(0, Nmax);
            int ry = rnd.Next(0, Nmax);
            int rz = rnd.Next(0, Nmax);

            const float maxV = 0.01f; // Angstrom / fm - (one bond length is approx. 1 Angstrom bonds and 1 femtosecond is approx. the time-step we will use)
            float velX = (float)rx * maxV / (float)Nmax;
            float velY = (float)ry * maxV / (float)Nmax;
            float velZ = (float)rz * maxV / (float)Nmax;

            // Construct atom
            var newAtom = new Atom
            {
                atom_ = atomType,
                r_ = pos,
                v_ = new Vector3(velX, velY, velZ)
            };

            // Add atom
            atoms_.Add(newAtom);
        }
        
        Console.WriteLine($"Done loading atoms from file {xyzFilePath}!");
}

    public void GenWaterSystem(string nameO, string nameH, Vector3 size, int molCount)
    {
        // :TODO: No atoms should be too close to the PBC!!!!
        Console.WriteLine($"Generating water molecules {nameH}-{nameO}-{nameH} for system size {size.X} x {size.Y} x {size.Z}...");
        var rnd = new Random();
        for(int i=0; i<molCount; i++)
        {
            const int maxIterations = 100;
            int iterations = 0;
            Atom[] waterMolecule;
            bool collisionO = false;
            do
            {
                // Choose a random pos and random angles
                const int Nmax = 10000;
                int nx = rnd.Next(-Nmax, Nmax);
                int ny = rnd.Next(-Nmax, Nmax);
                int nz = rnd.Next(-Nmax, Nmax);

                float posX = (float)nx * (size.X/2.0f) / (float)Nmax;
                float posY = (float)ny * (size.Y/2.0f) / (float)Nmax;
                float posZ = (float)nz * (size.Z/2.0f) / (float)Nmax;

                int rx = rnd.Next(0, Nmax);
                int ry = rnd.Next(0, Nmax);
                int rz = rnd.Next(0, Nmax);

                float rotX = (float)rx * 2.0f*(float)Math.PI / (float)Nmax;
                float rotY = (float)ry * 2.0f*(float)Math.PI / (float)Nmax;
                float rotZ = (float)rz * 2.0f*(float)Math.PI / (float)Nmax;

                // Generate an initial velocity for the molecule (i.e., O and both H get same velovity)
                const float maxV = 0.01f; // Angstrom / fm - (one bond length is approx. 1 Angstrom bonds and 1 femtosecond is approx. the time-step we will use)
                float velX = (float)rx * maxV / (float)Nmax;
                float velY = (float)ry * maxV / (float)Nmax;
                float velZ = (float)rz * maxV / (float)Nmax;

                // Try to generate an atom
                waterMolecule = GenWaterMolecule(nameO, nameH, new Vector3(posX, posY, posZ), new Vector3(rotX, rotY, rotZ), new Vector3(velX, velY, velZ));

                collisionO = DoesMoleculeCollide(waterMolecule[1], atoms_);
                iterations++;

                Console.WriteLine($"Placement attempt {iterations}!");
            
            } while(collisionO && iterations < maxIterations);
            
            atoms_.AddRange(waterMolecule);
            Console.WriteLine($"Molecule {i} of {molCount} was added!");
        }
        Console.WriteLine("Molecular water system has been created!");

        PerformBondAndAngleDetection();
    }

    public void PerformBondAndAngleDetection()
    {
        foreach(Atom atom in atoms_)
        {
            atom.associatedAngles_.RemoveAll(p => true);
        }

        Console.WriteLine("Start bond detection...");
        PerformBondDetection();
        Console.WriteLine("Bond detection done!");

        Console.WriteLine("Start angle detection...");
        for(int i=0; i<atoms_.Count; i++)
        {
            Atom atomI = atoms_[i];

            // Go through angles where atom_i is the end-point atom
            for(int j=0; j<atomI.bondedTo_.Count; j++)
            {
                Atom atomJ = atoms_[atomI.bondedTo_[j]];
                for(int k=0; k<atomJ.bondedTo_.Count; k++)
                {                    
                    (int i1, int i2, int i3) angle = new()
                    {
                        i1 = i,
                        i2 = atomI.bondedTo_[j],
                        i3 = atomJ.bondedTo_[k]
                    };

                    if((angle.i1 == angle.i2) || (angle.i1 == angle.i3) || (angle.i2 == angle.i3)) continue;
                    atomI.associatedAngles_.Add(angle);
                }
            }

            // Go through angles where atom_i is the central atom
            for(int j=0; j<atomI.bondedTo_.Count; j++)
            {
                for(int k=j+1; k<atomI.bondedTo_.Count; k++)
                {
                    (int i1, int i2, int i3) angle = new()
                    {
                        i1 = atomI.bondedTo_[j],
                        i2 = i,
                        i3 = atomI.bondedTo_[k]
                    };

                    if((angle.i1 == angle.i2) || (angle.i1 == angle.i3) || (angle.i2 == angle.i3)) continue;
                    atomI.associatedAngles_.Add(angle);
                }
            }
        }
        Console.WriteLine("Angle detection done!");
    }

    public void ConfigureAtoms(Dictionary<string, int> atomToIndexDict)
    {
        foreach(Atom atom in atoms_)
        {
            atom.atomTypeIndex_ = atomToIndexDict[atom.atom_];
        }
    }

    public void PrintAtoms()
    {
        Console.WriteLine("Index\t\tAtom\t\tX\t\tY\t\tZ\t\tTypeIndex\t\tBondCount\t\tAngles");
        for(int i=0; i<atoms_.Count; i++)        
        {
            Atom atom = atoms_[i];
            Console.Write($"{i}\t\t{atom.atom_}\t\t{atom.r_.X}\t\t{atom.r_.Y}\t\t{atom.r_.Z}\t\t{atom.atomTypeIndex_}\t\t{atom.bondedTo_.Count}\t\t");
            for(int j=0; j<atom.associatedAngles_.Count; j++)
            {
                if(j != 0) Console.Write(", ");
                Console.Write($"{atom.associatedAngles_[j].Item1} {atom.associatedAngles_[j].Item2} {atom.associatedAngles_[j].Item3}");
            }
            Console.WriteLine("");
        }
    }

    public void PrintAtomsXYZFormat()
    {
        Console.WriteLine($"{atoms_.Count}");
        Console.WriteLine($"XYZ file");
        foreach(Atom atom in atoms_)
        {
            Console.WriteLine($"{atom.atom_}\t\t{atom.r_.X}\t\t{atom.r_.Y}\t\t{atom.r_.Z}");
        }
    }

    private static bool DoesMoleculeCollide(Atom atom, List<Atom> atoms)
    {
        const float collisionRadiusThreshold = 3.0f;

        foreach(Atom atomInList in atoms)
        {
            if(Vector3.Distance(atom.r_, atomInList.r_) <= collisionRadiusThreshold)
            {
                return true;
            }
        }

        return false;
    }

    private static Atom[] GenWaterMolecule(string nameO, string nameH, Vector3 pos, Vector3 rot, Vector3 velocity)
    {
        const float mO = 15.999f;
        const float mH = 1.00784f;

        // Draw molecule in local coordinates. Use MolTwister to find coordinates.
        // First tutorial1 > mt_tut.md, then follow water instructions. Then print pdb.
        // MolTwister assumes distances in Angstrom.
        var posH1 = new Vector3(0.0f, 0.0f, 0.0f);
        var posO = new Vector3(0.957f, 0.0f, 0.0f);
        var posH2 = new Vector3(1.197f, 0.0f, 0.927f);

        // Find center of mass
        var rCOM = (posO*mO + posH1*mH + posH2*mH)/(mO + 2.0f*mH);

        // Translate to COM (want any atom at rCOM to be at the origin)
        posH1-= rCOM;
        posO-= rCOM;
        posH2-= rCOM;

        // Rotate around x, y, and z, and translate to pos
        var Rx = new Matrix4x4(1.0f, 0.0f, 0.0f, 0.0f,
                               0.0f, (float)Math.Cos(rot.X), -(float)Math.Sin(rot.X), 0.0f,
                               0.0f, (float)Math.Sin(rot.X), (float)Math.Cos(rot.X), 0.0f,
                               0.0f, 0.0f, 0.0f, 1.0f);

        var Ry = new Matrix4x4((float)Math.Cos(rot.Y), 0.0f, (float)Math.Sin(rot.Y), 0.0f,
                               0.0f, 1.0f, 0.0f, 0.0f,
                               -(float)Math.Sin(rot.Y), 0.0f, (float)Math.Cos(rot.Y), 0.0f,
                               0.0f, 0.0f, 0.0f, 1.0f);

        var Rz = new Matrix4x4((float)Math.Cos(rot.Z), -(float)Math.Sin(rot.Z), 0.0f, 0.0f,
                               (float)Math.Sin(rot.Z), (float)Math.Cos(rot.Z), 0.0f, 0.0f,
                               0.0f, 0.0f, 1.0f, 0.0f,
                               0.0f, 0.0f, 0.0f, 1.0f);

        var T = new Matrix4x4(1.0f, 0.0f, 0.0f, 0.0f,
                              0.0f, 1.0f, 0.0f, 0.0f,
                              0.0f, 0.0f, 1.0f, 0.0f,
                              pos.X, pos.Y, pos.Z, 1.0f);

        var M = T * Rz * Ry * Rx;

        posH1 = Vector3.Transform(posH1, M);
        posO = Vector3.Transform(posO, M);
        posH2 = Vector3.Transform(posH2, M);

        // Create atoms
        var atomH1 = new Atom
        {
            atom_ = nameH,
            r_ = posH1,
            v_ = velocity
        };
        var atomO = new Atom
        {
            atom_ = nameO,
            r_ = posO,
            v_ = velocity
        };
        var atomH2 = new Atom
        {
            atom_ = nameH,
            r_ = posH2,
            v_ = velocity
        };

        return [atomH1, atomO, atomH2];
    }

    private static bool IsBonded(Vector3 r1, Vector3 r2)
    {
        double R = (r2 - r1).Length();
        if((R > 0.5) && (R < 1.4))
        {
            return true;
        }

        return false;
    }

    private void PerformBondDetection()
    {
        foreach(Atom atom in atoms_)
        {
            atom.bondedTo_.RemoveAll(p => true);
        }

        for(int i=0; i<atoms_.Count; i++)
        {
            for(int j=i+1; j<atoms_.Count; j++)
            {
                if(IsBonded(atoms_[i].r_, atoms_[j].r_))
                {
                    atoms_[i].bondedTo_.Add(j);
                    atoms_[j].bondedTo_.Add(i);
                }
            }
        }
    }

    private List<Atom> atoms_ = [];
}