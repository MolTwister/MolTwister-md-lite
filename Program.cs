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

using System;
using System.Numerics;

namespace mdsim
{
    class Program
    {
        static void Main(string[] args)
        {
            double timeStep = 1.0;
            int numSteps = 1500;
            int stride = 1;

            Console.ForegroundColor = ConsoleColor.Yellow;
            Console.WriteLine("");
            Console.WriteLine("-------------------------------------------------------");
            Console.WriteLine("MDSim V1.0 - a C# based molecular dynamics simulator");
            Console.WriteLine("-------------------------------------------------------");
            Console.ForegroundColor = ConsoleColor.DarkYellow;
            Console.WriteLine("Algorithm: NVE - velocity Verlet");
            Console.WriteLine($"Time step: {timeStep} fs");
            Console.WriteLine($"Number of steps: {numSteps} fs");
            Console.WriteLine($"Output stride: {stride} fs");
            Console.WriteLine("");
            Console.ResetColor();

            MDIntegrator.Execute(timeStep, numSteps, stride);
        }
    }
}
