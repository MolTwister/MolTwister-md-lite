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
using System.Reflection.Metadata;
using System.Runtime.ConstrainedExecution;

namespace mdsim;

public class MDIntegrator
{
    private enum EPropagationStep { step1=0, step2 }

    public static void Execute(double timeStep, int numTimeSteps, int outputEvery)
    {
        // Set up force field parameters (take from MolTwister tutorial to find TIP3P water model)
        var forceField = new ForceField();
        forceField.AddMass("O", 15.999);
        forceField.AddMass("H", 1.007);

        forceField.AddCoulomb("O", -0.83);
        forceField.AddCoulomb("H", 0.415);

        forceField.AddHarmonicBond("O", "H", 1882.8, 0.9572); // k in kJ/mol per Angstrom^2, r0 in Angstrom

        forceField.AddHarmonicAngle("H", "O", "H", 230.12, 104.52); // k in kJ/mol per rad, theta0 in degrees

        forceField.AddLennardJones("O", "O", 0.426768, 3.188); // epsilon in kJ/mol, sigma in Angstrom

        // Obtain force-field matrix
        ForceFieldMatrix forceFieldMatrix = forceField.GenForceFieldMatrix();

        // Obtain mapping from atom type strin to atom type index
        Dictionary<string, int> atomToIndexDict = forceField.GenAtomToIndexDict();

        // Create initial system of water molecules with random initial positions and velocities
        var atoms = new Atoms();
        var minBoundingBox = new Vector3(-15.0f, -15.0f, -15.0f);
        var maxBoundingBox = new Vector3(15.0f, 15.0f, 15.0f);
        atoms.LoadWaterSystemFromXYZFile("packmol/water_box.xyz");
        atoms.PerformBondAndAngleDetection();
        atoms.ConfigureAtoms(atomToIndexDict);

        // Retrieve reference to atoms list
        List<Atom> atomList = atoms.GetAtoms();

        // Write an XYZ file to contain the initial configuration (coordinates and atom names) of the atoms in the system
        XYZFileWriter.WriteSingleFrame(atomList, "out/init.xyz", false);
        XYZFileWriter.WriteSingleFrame(atomList, "out/traj.xyz", false);
        DCDFileWriter.WriteDCDHeader("out/traj.dcd", atomList.Count, numTimeSteps / outputEvery, outputEvery, (float)timeStep, minBoundingBox, maxBoundingBox);

        // Initialize the force calculator with size of system and force field matrix
        var forceCalculator = new ForceCalculator(forceFieldMatrix, minBoundingBox, maxBoundingBox);

        // Enter into the molecular dynamics loop
        for(int i=0; i<numTimeSteps; i++)
        {
            // Propagate all atoms in the two velocity Verlet steps
            List<Vector3> forces = CalcForces(atomList, forceCalculator);
            PropagateAtoms(atomList, forces, forceFieldMatrix, timeStep, EPropagationStep.step1);
            forces = CalcForces(atomList, forceCalculator);
            PropagateAtoms(atomList, forces, forceFieldMatrix, timeStep, EPropagationStep.step2);

            // Wrap coordinates across periodic boundaries
            for(int k=0; k<atomList.Count; k++)
            {
                // Apply periodic boundary contitions (PBC) by moving atoms across the periodic boundaries if outside
                atomList[k].r_ = WrapCoordinate(atomList[k].r_, minBoundingBox, maxBoundingBox);
            }

            // Report progress to the console (step, time[fs], energy, temperature)
            if(i % outputEvery == 0)
            {
                double t = i*timeStep;
                double Ek = forceCalculator.CalcTotalKineticEnergy(atomList);
                double U = forceCalculator.CalcTotalPotential(atomList);
                Console.WriteLine($"{i, -16}\t\t{t, -16}\t\t{Ek, -32}\t\t{U, -32}\t\t{Ek+U, -32}");
                XYZFileWriter.WriteSingleFrame(atomList, "out/traj.xyz", true);
                DCDFileWriter.WriteSingleFrame(atomList, "out/traj.dcd");
                DCDFileWriter.UpdateFrameCount("out/traj.dcd");
            }
        }
    }

    private static List<Vector3> CalcForces(List<Atom> atomList, ForceCalculator forceCalculator)
    {
        var forces = new List<Vector3>();

        for(int k=0; k<atomList.Count; k++)
        {
            // Calculate force on atom k
            Vector3 F = forceCalculator.CalcForceOn(k, atomList);

            // Put in force-limits
            if(F.Length() > 2.0E-6)
            {
                Console.WriteLine($"Force {F.Length()} exceeded limit, will apply force cutoff!");
                F = 2.0E-6f * F * (1.0f/F.Length());  // limit=2E-6 N => 0.5 Angstrom displacement per femtosecond for force term in the velocity Verlet term
            }

            forces.Add(F);
        }

        return forces;
    }

    private static void PropagateAtoms(List<Atom> atomList, List<Vector3> forces, ForceFieldMatrix forceFieldMatrix, double timeStep, EPropagationStep step)
    {
        // Propagate all atoms
        for(int k=0; k<atomList.Count; k++)
        {
            // Propagate atom k based on foces
            Vector3 r = atomList[k].r_;
            Vector3 v = atomList[k].v_;
            int n = atomList[k].atomTypeIndex_;
            float m = (float)forceFieldMatrix.massMatrix_[n];
            (Vector3 rr, Vector3 vv) = (step == EPropagationStep.step1) ? 
                        VelocityVerletPropagator.PropagateBeforeForceEval(r, v, m, forces[k], (float)timeStep)
                      : VelocityVerletPropagator.PropagateAfterForceEval(r, v, m, forces[k], (float)timeStep);

            // Put in velocity limits
            if(vv.Length() > 0.5f)
            {
                Console.WriteLine($"Velocity {vv.Length()} exceeded limit, will apply velocity cutoff!");
                vv = 0.5f * vv * (1.0f/vv.Length()); // limit=0.5 Angstrom per femtosecond
            }

            // Update atom coordinate and velocity
            atomList[k].r_ = rr;
            atomList[k].v_ = vv;
        }
    }

    private static Vector3 WrapCoordinate(Vector3 r, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        var rr = new Vector3(r.X, r.Y, r.Z);
        float lx = maxBoundingBox.X - minBoundingBox.X;
        float ly = maxBoundingBox.Y - minBoundingBox.Y;
        float lz = maxBoundingBox.Z - minBoundingBox.Z;

        if(r.X > maxBoundingBox.X) rr.X-= lx;
        if(r.X < minBoundingBox.X) rr.X+= lx;

        if(r.Y > maxBoundingBox.Y) rr.Y-= ly;
        if(r.Y < minBoundingBox.Y) rr.Y+= ly;

        if(r.Z > maxBoundingBox.Z) rr.Z-= lz;
        if(r.Z < minBoundingBox.Z) rr.Z+= lz;

        return rr;
    }
}