import matplotlib.pyplot as plt

xFit = []
yFit = []
a = 0.0015 # Angstrom^2 / fs
for i in range(0, 10000, 200):
    t = i * 100 # 100 fs between frames
    f = a * t
    xFit.append(t)
    yFit.append(f)

xValues = []
yValues = []
dataPartStarted = False
with open("msd.dat", "r") as dataFile:
    lineList = dataFile.readlines()
    for i in range(0, len(lineList)):
        line = lineList[i]
        if dataPartStarted:
            values = line.split()
            if len(values) > 1:
                ind = float(values[0]) # Index
                msd = float(values[1]) # MSD [AA^2]

                xValues.append(ind * 100) # 100 fs between frames
                yValues.append(msd)
        if line.find("Index") != -1:
            dataPartStarted = True

plt.figure(figsize=(6, 4))
plt.plot(xValues, yValues)
plt.plot(xFit, yFit, color='black', linestyle='--')

plt.title("Mean square displacement")
plt.xlabel("t [fs]")
plt.ylabel("MSD [AA^2]")

plt.show()

