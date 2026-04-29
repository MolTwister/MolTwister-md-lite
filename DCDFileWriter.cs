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

using System.Text;
using System.Numerics;

namespace mdsim;

public static class DCDFileWriter
{
    // Method to write the main header for the DCD file
    public static void WriteDCDHeader(string filePath, int numberOfAtoms, int totalFrames, int stride, float timeStep, Vector3 minBoundingBox, Vector3 maxBoundingBox)
    {
        _minBoundingBox = minBoundingBox;
        _maxBoundingBox = maxBoundingBox;

        using(BinaryWriter writer = new BinaryWriter(File.Open(filePath, FileMode.Create)))
        {
            List<uint> writeSeq1 = [1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 84, 164, 2];
            List<uint> writeSeq2 = [164, 4];
        
            // Writing header data
            writer.Write((uint)84); // Initial integer record marker
            writer.Write(Encoding.ASCII.GetBytes("CORD")); // File identifier for DCD files
            writer.Write((uint)0); // Number of frames (to be updated)
            writer.Write((uint)1); // Starting frame index
            writer.Write((uint)stride); // Frame step
            for(int i=0; i<6; i++) writer.Write((uint)0); // Six zero paddings
            writer.Write(timeStep); // Time-step
            foreach(uint v in writeSeq1) writer.Write(v); // Write one '1', eight '0', one '1', Fortran record length end, Fortran record length begin, read one '2'
            writer.Write(Encoding.ASCII.GetBytes("Writtern by MD sim".PadRight(80))); // Description A
            writer.Write(Encoding.ASCII.GetBytes(DateTime.Now.ToString().PadRight(80))); // Description B
            foreach(uint v in writeSeq2) writer.Write(v); // Write Fortran record length end, Fortran record length begin
            writer.Write((uint)numberOfAtoms); // Number of atoms in the system
            writer.Write((uint)4); // Record size marker end
        }
    }

    // Method to write a single frame of coordinates to the DCD file
    public static void WriteSingleFrame(List<Atom> atomList, string filePath)
    {
        using(BinaryWriter writer = new BinaryWriter(File.Open(filePath, FileMode.Append)))
        {
            // Write record header
            writer.Write((uint)48); // Fortran record length
            writer.Write((double)(_maxBoundingBox.X - _minBoundingBox.X)); // Box X
            writer.Write((double)0.0); // Angle X
            writer.Write((double)(_maxBoundingBox.Y - _minBoundingBox.Y)); // Box Y
            writer.Write((double)0.0); // Angle Y
            writer.Write((double)0.0); // Angle Z
            writer.Write((double)(_maxBoundingBox.Z - _minBoundingBox.Z)); // Box Z
            writer.Write((uint)48); // Fortran record length

            int numberOfAtoms = atomList.Count;

            // Write coordinate record marker
            writer.Write((uint)(4 * numberOfAtoms));

            // Write X coordinates
            foreach(Atom atom in atomList)
            {
                writer.Write((float)atom.r_.X);
            }

            // End coordinate record marker
            writer.Write((uint)(4 * numberOfAtoms));

            // Repeat for Y and Z coordinates
            writer.Write((uint)(4 * numberOfAtoms));
            foreach(Atom atom in atomList)
            {
                writer.Write((float)atom.r_.Y);
            }
            writer.Write((uint)(4 * numberOfAtoms));

            writer.Write((uint)(4 * numberOfAtoms));
            foreach(Atom atom in atomList)
            {
                writer.Write((float)atom.r_.Z);
            }
            writer.Write((uint)(4 * numberOfAtoms));

            _framesWritten++;
        }
    }

    // Method to update the frame count in the DCD header after writing
    public static void UpdateFrameCount(string filePath)
    {
        using(FileStream fs = new FileStream(filePath, FileMode.Open, FileAccess.Write))
        using(BinaryWriter writer = new BinaryWriter(fs))
        {
            // Move to the position of the frame count in the header (8 bytes offset)
            fs.Seek(8, SeekOrigin.Begin);
            writer.Write((uint)_framesWritten);
        }
    }

    private static int _framesWritten = 0;
    private static Vector3 _minBoundingBox;
    private static Vector3 _maxBoundingBox;
}
