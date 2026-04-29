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

using System.Data;
using System.Numerics;

namespace mdsim;

public static class Vector3Extender
{
    public static float LengthAcrossPBC(this Vector3 v, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        double lx = maxBoundingBox.X - minBoundingBox.X;
        double ly = maxBoundingBox.Y - minBoundingBox.Y;
        double lz = maxBoundingBox.Z - minBoundingBox.Z;

        double dx = v.X - lx*Math.Round(v.X / lx);
        double dy = v.Y - ly*Math.Round(v.Y / ly);
        double dz = v.Z - lz*Math.Round(v.Z / lz);

        return (float)Math.Sqrt(dx*dx + dy*dy + dz*dz);
    }

    public static Vector3 VecAcrossPBC(this Vector3 v, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        double lx = maxBoundingBox.X - minBoundingBox.X;
        double ly = maxBoundingBox.Y - minBoundingBox.Y;
        double lz = maxBoundingBox.Z - minBoundingBox.Z;

        double dx = -Math.Sign(v.X) * (lx*Math.Round(Math.Abs(v.X)/lx) - Math.Sign(v.X)*v.X);
        double dy = -Math.Sign(v.Y) * (ly*Math.Round(Math.Abs(v.Y)/ly) - Math.Sign(v.Y)*v.Y);
        double dz = -Math.Sign(v.Z) * (lz*Math.Round(Math.Abs(v.Z)/lz) - Math.Sign(v.Z)*v.Z);

        return new Vector3((float)dx, (float)dy, (float)dz);
    }
}

public class ForceCalculator
{
    public ForceCalculator(ForceFieldMatrix forceFieldMatrix, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        forceFieldMatrix_ = forceFieldMatrix;
        minBoundingBox_ = minBoundingBox;
        maxBoundingBox_ = maxBoundingBox;
    }

    public double CalcTotalPotential(List<Atom> atoms)
    {
        double Utot = 0;

        // Calculate Coulomb potential
        for(int i=0; i<atoms.Count; i++)
        {
            for(int j=i+1; j<atoms.Count; j++)
            {
                if(IsBonded(i, j, atoms)) continue;
                int atomTypeR1 = atoms[i].atomTypeIndex_;
                int atomTypeR2 = atoms[j].atomTypeIndex_;
                double? q1 = forceFieldMatrix_.colulombMatrix_[atomTypeR1];
                double? q2 = forceFieldMatrix_.colulombMatrix_[atomTypeR2];
                if((q1 == null) || (q2 == null)) continue;
                Utot+= PotentialCoulomb(atoms[i].r_, atoms[j].r_, q1.Value, q2.Value, minBoundingBox_, maxBoundingBox_);
            }
        }

        // Calculate harmonic bond potential
        for(int i=0; i<atoms.Count; i++)
        {
            for(int j=i+1; j<atoms.Count; j++)
            {
                if(!IsBonded(i, j, atoms)) continue;
                int atomTypeR1 = atoms[i].atomTypeIndex_;
                int atomTypeR2 = atoms[j].atomTypeIndex_;
                var a = forceFieldMatrix_.harmonicBondMatrix_[atomTypeR1][atomTypeR2];
                if(a == null) continue;
                Utot+= PotentialHarmonicBond(atoms[i].r_, atoms[j].r_, a.Value.k, a.Value.r0, minBoundingBox_, maxBoundingBox_);
            }
        }

        // Calculate harmonic angle potential
        for(int i=0; i<atoms.Count; i++)
        {
            List<(int i1, int i2, int i3)> associatedAngles = atoms[i].associatedAngles_;
            
            for(int j=0; j<associatedAngles.Count; j++)
            {
                // We only want to count the angles where atom i is the center atom of the angle, hence avoiding double counting of bonds
                if(i == associatedAngles[j].i2)
                {
                    var (i1, i2, i3) = associatedAngles[j];

                    Atom atom1 = atoms[i1];
                    Atom atom2 = atoms[i2];
                    Atom atom3 = atoms[i3];

                    var a = forceFieldMatrix_.harmonicAngleMatrix_[atom1.atomTypeIndex_][atom2.atomTypeIndex_][atom3.atomTypeIndex_];
                    if(a == null) continue;

                    Utot+= PotentialHarmonicAngle(atom1.r_, atom2.r_, atom3.r_, a.Value.k, a.Value.theta0, minBoundingBox_, maxBoundingBox_, false);
                }
            }
        }

        // Calculate Lennard-Jones potential
        for(int i=0; i<atoms.Count; i++)
        {
            for(int j=i+1; j<atoms.Count; j++)
            {
                int atomTypeR1 = atoms[i].atomTypeIndex_;
                int atomTypeR2 = atoms[j].atomTypeIndex_;
                var a = forceFieldMatrix_.lennardJonesMatrix_[atomTypeR1][atomTypeR2];
                if(a == null) continue;
                Utot+= PotentialLennardJones(atoms[i].r_, atoms[j].r_, a.Value.epsilon, a.Value.sigma, minBoundingBox_, maxBoundingBox_);
            }
        }

        return Utot;
    }

    public double CalcTotalKineticEnergy(List<Atom> atoms)
    {
        const double NA = 6.02214076E23;
        const double atomicMassToMass = 1.67E-27; // 1 u = 1.67E-27 kg
        const double jouleToKjPerMol = 1.0E-3 * NA;

        double EkTot = 0.0;
        for(int i=0; i<atoms.Count; i++)
        {
            Vector3 v = atoms[i].v_; // Angstrom / fs
            float vAbs = v.Length() * 1.0E5f; // m/s
            int atomType = atoms[i].atomTypeIndex_;
            double? M = forceFieldMatrix_.massMatrix_[atomType];
            if(M != null)
            {
                double m = M.Value * atomicMassToMass;
                double Ek = 0.5 * m * vAbs*vAbs * jouleToKjPerMol; // kJ/mol
                EkTot+= Ek;
            }
        }

        return EkTot;
    }

    public Vector3 CalcForceOn(int atomIndex, List<Atom> atoms)
    {
        var Ftot = new Vector3(0.0f, 0.0f, 0.0f);

        // Calculate Coulomb force on the given atom
        for(int i=0; i<atoms.Count; i++)
        {
            if(i == atomIndex) continue;
            if(IsBonded(i, atomIndex, atoms)) continue;
            int atomTypeR1 = atoms[i].atomTypeIndex_;
            int atomTypeR2 = atoms[atomIndex].atomTypeIndex_;
            double? q1 = forceFieldMatrix_.colulombMatrix_[atomTypeR1];
            double? q2 = forceFieldMatrix_.colulombMatrix_[atomTypeR2];
            if((q1 == null) || (q2 == null)) continue;
            Ftot+= ForceCoulombOnR2(atoms[i].r_, atoms[atomIndex].r_, q1.Value, q2.Value, minBoundingBox_, maxBoundingBox_);
        }

        // Calculate harmonic bond force on the given atom
        for(int i=0; i<atoms.Count; i++)
        {
            if(i == atomIndex) continue;
            if(!IsBonded(i, atomIndex, atoms)) continue;
            int atomTypeR1 = atoms[i].atomTypeIndex_;
            int atomTypeR2 = atoms[atomIndex].atomTypeIndex_;
            var a = forceFieldMatrix_.harmonicBondMatrix_[atomTypeR1][atomTypeR2];
            if(a == null) continue;
            Ftot+= ForceHarmonicBondOnR2(atoms[i].r_, atoms[atomIndex].r_, a.Value.k, a.Value.r0, minBoundingBox_, maxBoundingBox_);
        }

        // Calculate harmonic angle force on the given atom
        List<(int i1, int i2, int i3)> associatedAngles = atoms[atomIndex].associatedAngles_;
        for(int j=0; j<associatedAngles.Count; j++)
        {
            var (i1, i2, i3) = associatedAngles[j];

            Atom atom1 = atoms[i1];
            Atom atom2 = atoms[i2];
            Atom atom3 = atoms[i3];

            var a = forceFieldMatrix_.harmonicAngleMatrix_[atom1.atomTypeIndex_][atom2.atomTypeIndex_][atom3.atomTypeIndex_];
            if(a == null) continue;

            if(atomIndex == i1) // This atom is the end point atom of angle at r1
            {
                Ftot+= ForceHarmonicAnglePotentialR1(atom1.r_, atom2.r_, atom3.r_, a.Value.k, a.Value.theta0, minBoundingBox_, maxBoundingBox_);
            }
            else if(atomIndex == i3) // This atom is the end point atom of angle at r3
            {
                Ftot+= ForceHarmonicAnglePotentialR1(atom3.r_, atom2.r_, atom1.r_, a.Value.k, a.Value.theta0, minBoundingBox_, maxBoundingBox_);
            }
            else // This atom is the central atom of angle at r2
            {
                Ftot+= ForceHarmonicAnglePotentialR2(atom1.r_, atom2.r_, atom3.r_, a.Value.k, a.Value.theta0, minBoundingBox_, maxBoundingBox_);
            }
        }

        // Calculate Lennard-Jones force on the given atom
        for(int i=0; i<atoms.Count; i++)
        {
            if(i == atomIndex) continue;
            int atomTypeR1 = atoms[i].atomTypeIndex_;
            int atomTypeR2 = atoms[atomIndex].atomTypeIndex_;
            var a = forceFieldMatrix_.lennardJonesMatrix_[atomTypeR1][atomTypeR2];
            if(a == null) continue;
            Ftot+= ForceLennardJonesOnR2(atoms[i].r_, atoms[atomIndex].r_, a.Value.epsilon, a.Value.sigma, minBoundingBox_, maxBoundingBox_);
        }

        return Ftot;
    }

    private static bool IsBonded(int indexAtom1, int indexAtom2, List<Atom> atoms)
    {
        Atom atom1 = atoms[indexAtom1];
        for(int i=0; i<atom1.bondedTo_.Count; i++)
        {
            if(atom1.bondedTo_[i] == indexAtom2) return true;
        }

        Atom atom2 = atoms[indexAtom2];
        for(int i=0; i<atom2.bondedTo_.Count; i++)
        {
            if(atom2.bondedTo_[i] == indexAtom1) return true;
        }

        return false;
    }

    private static Vector3 DerivativeR2(Vector3 r1, Vector3 r2, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        double R = (r2 - r1).LengthAcrossPBC(minBoundingBox, maxBoundingBox);
        Vector3 r = (r2 - r1).VecAcrossPBC(minBoundingBox, maxBoundingBox);
        return r * (-1.0f/(float)R);
    }

    private static double PotentialCoulomb(Vector3 r1, Vector3 r2, double q1, double q2, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        // Search for permittivity in vacuum on Wiki to find epsilon0 in Coulomb potential
        // Search for elementary charge to find e in Coulomb potential
        // Be sure to use SI units, but return in kJ/mol.
        const double NA = 6.02214076E23;
        const double epsilon0 = 8.8541878188E-12; // C^2 kg^-1 m^-3 s^2
        const double e = 1.602176634E-19; // C
        const double e2 = e*e;
        double K = q1*q2*e2 / (4.0*Math.PI*epsilon0);

        double R = (r2 - r1).LengthAcrossPBC(minBoundingBox, maxBoundingBox) * 1.0E-10; // m (note that here the length in the equation is in meters, but r1 and r2 are in units of Angstrom)
        
        return K * NA  / (R * 1000.0); // kJ/mol
    }

    private static Vector3 ForceCoulombOnR2(Vector3 r1, Vector3 r2, double q1, double q2, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        double dU = DerivativeCoulombPotential(r1, r2, q1, q2, minBoundingBox, maxBoundingBox);
        Vector3 dR = DerivativeR2(r1, r2, minBoundingBox, maxBoundingBox);
        return dR * (float)dU;
    }

    private static double DerivativeCoulombPotential(Vector3 r1, Vector3 r2, double q1, double q2, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        // Search for permittivity in vacuum on Wiki to find epsilon0 in Coulomb potential
        // Search for elementary charge to find e in Coulomb potential
        // Be sure to use SI units
        const double epsilon0 = 8.8541878188E-12; // C^2 kg^-1 m^-3 s^2
        const double e = 1.602176634E-19; // C
        const double e2 = e*e;
        double K = q1*q2*e2 / (4.0*Math.PI*epsilon0);

        double R = (r2 - r1).LengthAcrossPBC(minBoundingBox, maxBoundingBox) * 1.0E-10; // m (note that here the length in the equation is in meters, but r1 and r2 are in units of Angstrom)
        double R2 = R*R;
        
        return -K / R2; // N (Newton)
    }

    private static double PotentialHarmonicBond(Vector3 r1, Vector3 r2, double k, double r0, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        double R = (r2 - r1).LengthAcrossPBC(minBoundingBox, maxBoundingBox); // Angstrom (note that here the length in the equation is in Angstrom)
        double Rr0 = R - r0;
        return k * Rr0 * Rr0; // [k] = kJ/mol per Angstrom^2. We want the output to be in kJ/mol.
    }

    private static Vector3 ForceHarmonicBondOnR2(Vector3 r1, Vector3 r2, double k, double r0, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        double dU = DerivativeHarmonicBondPotential(r1, r2, k, r0, minBoundingBox, maxBoundingBox);
        Vector3 dR = DerivativeR2(r1, r2, minBoundingBox, maxBoundingBox);
        return dR * (float)dU;
    }

    private static double DerivativeHarmonicBondPotential(Vector3 r1, Vector3 r2, double k, double r0, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        const double NA = 6.02214076E23;
        double R = (r2 - r1).LengthAcrossPBC(minBoundingBox, maxBoundingBox); // Angstrom (note that here the length in the equation is in Angstrom)
        return 2.0 * k * (R - r0) * 1.0E13 / NA; // [k] = kJ/mol per Angstrom^2. Thus, we must multiply with 10^13/NA, where NA=6.022E23 is Avogadros number, to return in units of J/m (Joule / meter) = N (Newton)
    }

    private static double PotentialHarmonicAngle(Vector3 r1, Vector3 r2, Vector3 r3, double k, double theta0, Vector3 minBoundingBox, Vector3 maxBoundingBox, bool outputInJoule=true)
    {
        const double NA = 6.02214076E23;
        Vector3 u = (r1 - r2).VecAcrossPBC(minBoundingBox, maxBoundingBox); 
        Vector3 v = (r3 - r2).VecAcrossPBC(minBoundingBox, maxBoundingBox); 
        float uLen = u.Length();
        float vLen = v.Length();
        double cosTheta = Vector3.Dot(u, v) / (uLen * vLen);
        double theta = Math.Acos(cosTheta);
        double dist = theta - theta0 * Math.PI / 180.0;
        double U = k * dist*dist; // [k] = kJ / mol per rad^2. Thus, we must multiply with 1000/NA, where NA=6.022E23 is Avogadros number, to return in units of J/rad (Joule / rad)
        if(outputInJoule) U*= (1.0E3 / NA);
        return U;
    }

    private static Vector3 ForceHarmonicAnglePotentialR1(Vector3 r1, Vector3 r2, Vector3 r3, double k, double theta0, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        // We will perform a numerical gradient derivative
        const float delta = (float)1E-6; // Angstrom (since r1, r2, and r3 are in Angstrom)
        const float delta2 = 2.0f*delta;
        const float angstromToMeter = 1.0E-10f;

        double U2x = PotentialHarmonicAngle(r1 + new Vector3(delta, 0.0f, 0.0f), r2, r3, k, theta0, minBoundingBox, maxBoundingBox);
        double U2y = PotentialHarmonicAngle(r1 + new Vector3(0.0f, delta, 0.0f), r2, r3, k, theta0, minBoundingBox, maxBoundingBox);
        double U2z = PotentialHarmonicAngle(r1 + new Vector3(0.0f, 0.0f, delta), r2, r3, k, theta0, minBoundingBox, maxBoundingBox);

        double U1x = PotentialHarmonicAngle(r1 + new Vector3(-delta, 0.0f, 0.0f), r2, r3, k, theta0, minBoundingBox, maxBoundingBox);
        double U1y = PotentialHarmonicAngle(r1 + new Vector3(0.0f, -delta, 0.0f), r2, r3, k, theta0, minBoundingBox, maxBoundingBox);
        double U1z = PotentialHarmonicAngle(r1 + new Vector3(0.0f, 0.0f, -delta), r2, r3, k, theta0, minBoundingBox, maxBoundingBox);

        double dU_dx = (U2x - U1x) / (delta2*angstromToMeter); // Since U1 and U2 are in Joules (J), then we need delta2 to be in meters (m) to get dU/dx in Newton (N)
        double dU_dy = (U2y - U1y) / (delta2*angstromToMeter);
        double dU_dz = (U2z - U1z) / (delta2*angstromToMeter);

        return new Vector3(-(float)dU_dx, -(float)dU_dy, -(float)dU_dz);
    }

    private static Vector3 ForceHarmonicAnglePotentialR2(Vector3 r1, Vector3 r2, Vector3 r3, double k, double theta0, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        // We will perform a numerical gradient derivative
        const float delta = (float)1E-6; // Angstrom (since r1, r2, and r3 are in Angstrom)
        const float delta2 = 2.0f*delta;
        const float angstromToMeter = 1.0E-10f;

        double U2x = PotentialHarmonicAngle(r1, r2 + new Vector3(delta, 0.0f, 0.0f), r3, k, theta0, minBoundingBox, maxBoundingBox);
        double U2y = PotentialHarmonicAngle(r1, r2 + new Vector3(0.0f, delta, 0.0f), r3, k, theta0, minBoundingBox, maxBoundingBox);
        double U2z = PotentialHarmonicAngle(r1, r2 + new Vector3(0.0f, 0.0f, delta), r3, k, theta0, minBoundingBox, maxBoundingBox);

        double U1x = PotentialHarmonicAngle(r1, r2 + new Vector3(-delta, 0.0f, 0.0f), r3, k, theta0, minBoundingBox, maxBoundingBox);
        double U1y = PotentialHarmonicAngle(r1, r2 + new Vector3(0.0f, -delta, 0.0f), r3, k, theta0, minBoundingBox, maxBoundingBox);
        double U1z = PotentialHarmonicAngle(r1, r2 + new Vector3(0.0f, 0.0f, -delta), r3, k, theta0, minBoundingBox, maxBoundingBox);

        double dU_dx = (U2x - U1x) / (delta2*angstromToMeter); // Since U1 and U2 are in Joules (J), then we need delta2 to be in meters (m) to get dU/dx in Newton (N)
        double dU_dy = (U2y - U1y) / (delta2*angstromToMeter);
        double dU_dz = (U2z - U1z) / (delta2*angstromToMeter);

        return new Vector3(-(float)dU_dx, -(float)dU_dy, -(float)dU_dz);
    }

    private static double PotentialLennardJones(Vector3 r1, Vector3 r2, double epsilon, double sigma, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        double R = (r2 - r1).LengthAcrossPBC(minBoundingBox, maxBoundingBox); // Angstrom (note that here the length into the equation is in Angstrom)
        double sigma_r = sigma / R;
        double sigma_r3 = sigma_r * sigma_r * sigma_r;
        double sigma_r6 = sigma_r3 * sigma_r3;
        double sigma_r12 = sigma_r6 * sigma_r6;
        return 4.0 * epsilon * (sigma_r12 - sigma_r6); // [epsilon = kJ/mol] and we want to return the value in kJ/mol.
    }

    private static Vector3 ForceLennardJonesOnR2(Vector3 r1, Vector3 r2, double epsilon, double sigma, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        double dU = DerivativeLennardJonesPotential(r1, r2, epsilon, sigma, minBoundingBox, maxBoundingBox);
        Vector3 dR = DerivativeR2(r1, r2, minBoundingBox, maxBoundingBox);
        return dR * (float)dU;
    }

    private static double DerivativeLennardJonesPotential(Vector3 r1, Vector3 r2, double epsilon, double sigma, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        const double NA = 6.02214076E23;
        double R = (r2 - r1).LengthAcrossPBC(minBoundingBox, maxBoundingBox); // Angstrom (note that here the length into the equation is in Angstrom)
        double sigma_r = sigma / R;
        double sigma_r3 = sigma_r * sigma_r * sigma_r;
        double sigma_r6 = sigma_r3 * sigma_r3;
        double sigma_r12 = sigma_r6 * sigma_r6;
        return (4.0 * epsilon * (6.0*sigma_r6 - 12.0*sigma_r12) / R) * (1.0E13 / NA); // [epsilon = kJ/mol]. Thus, we must multiply with 10^13/NA, where NA=6.022E23 is Avogadros number, to return in units of J/m (Joule / meter) = Newton (N)
    }

    private ForceFieldMatrix forceFieldMatrix_;
    private Vector3 minBoundingBox_;
    private Vector3 maxBoundingBox_;
}