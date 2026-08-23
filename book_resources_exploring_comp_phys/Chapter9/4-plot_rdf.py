import matplotlib.pyplot as plt

xValues = []
yValues = []
dataPartStarted = False
with open("rdf.dat", "r") as dataFile:
    lineList = dataFile.readlines()
    for i in range(0, len(lineList)):
        line = lineList[i]
        if dataPartStarted:
            values = line.split()
            if len(values) > 3:
                r = float(values[0]) # Angstrom
                p = float(values[3]) # RDF

                xValues.append(r)
                yValues.append(p)
        if line.find("-----") != -1:
            dataPartStarted = True

plt.figure(figsize=(6, 4))
plt.plot(xValues, yValues)

plt.xlim(0, 8)
plt.ylim(0, 3.5)

plt.title("Radial distribution function")
plt.xlabel("r [Angstrom]")
plt.ylabel("RDF")

plt.show()

