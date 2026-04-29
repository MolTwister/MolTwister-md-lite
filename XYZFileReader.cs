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
using System.IO;
using mdsim;
using System.Globalization;

public class XYZFileReader
{
    public XYZFileReader(string filePath)
    {
        _linePos = 0;
        _fileLines = File.ReadAllLines(filePath);
    }

    public List<(string atomType, Vector3 pos)>? ReadNextRecord()
    {
        var record = new List<(string atomType, Vector3 pos)>();

        if(_linePos >= _fileLines.Length) return null;
        if(_fileLines.Length <= 0) return null;
        int atomCount = Convert.ToInt32(_fileLines[_linePos++]);

        _linePos++; // Account for description header by skipping it

        for(int i=0; i<atomCount; i++)
        {
            if(i < _fileLines.Length)
            {
                string line = _fileLines[_linePos++];
                string[] lineElements = line.Split(" ", StringSplitOptions.RemoveEmptyEntries);
                if(lineElements.Length == 4)
                {
                    string atomType = lineElements[0];
                    double x = Convert.ToDouble(lineElements[1], CultureInfo.InvariantCulture);
                    double y = Convert.ToDouble(lineElements[2], CultureInfo.InvariantCulture);
                    double z = Convert.ToDouble(lineElements[3], CultureInfo.InvariantCulture);

                    record.Add((atomType, new Vector3((float)x, (float)y, (float)z)));
                }
            }
        }

        return record;
    }

    private string[] _fileLines = [];
    private int _linePos = 0;
}