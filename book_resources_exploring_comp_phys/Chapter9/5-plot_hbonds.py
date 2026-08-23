import matplotlib.pyplot as plt

xValues = []
yValues = []
dataPartStarted = False
with open("hbonds.dat", "r") as dataFile:
    lineList = dataFile.readlines()
    for i in range(0, len(lineList)):
        line = lineList[i]
        if dataPartStarted:
            values = line.split()
            if len(values) > 6:
                t = float(values[6]) * 100 / 1000 # Time [ps]
                n = float(values[1])              # Count

                xValues.append(t)
                yValues.append(n)
        if line.find("Index") != -1:
            dataPartStarted = True

plt.figure(figsize=(6, 4))
plt.plot(xValues, yValues)

plt.title("Hydrogen bond count")
plt.xlabel("t [ps]")
plt.ylabel("N")

plt.show()

