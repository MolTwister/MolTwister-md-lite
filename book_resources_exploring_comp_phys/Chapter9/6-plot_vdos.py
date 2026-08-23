import matplotlib.pyplot as plt

xValues = []
yValues = []
with open("vdos.dat", "r") as dataFile:
    lineList = dataFile.readlines()
    for i in range(2, len(lineList)):
        line = lineList[i]
        values = line.split()
        if len(values) > 5:
            l = float(values[4]) # nanometer
            v = float(values[5]) # VDOS

            xValues.append(l)
            yValues.append(v)

plt.figure(figsize=(6, 4))
plt.plot(xValues, yValues)
plt.fill_between(xValues, yValues, 0, color='lightblue')

plt.xlim([1780, 6000])
plt.ylim([0,0.00150])

plt.title("Vibrational density of states")
plt.xlabel("lambda [nm]")
plt.ylabel("VDOS")

plt.show()

