import matplotlib.pyplot as plt

def auTokJMol(au):
    return au * 2625.5

def auToAngstrom(au):
    return au / 1.8897

N = 50
dist = 8.0 # a.u.
xValues = []
yValues = []
with open("energies.dat", "r") as energiesFile:
    energiesString = energiesFile.readlines()
    for i in range(0, len(energiesString)):
        energyLine = energiesString[i]
        energy = energyLine.replace("RESC FINAL ENERGY:", "")

        r = auToAngstrom(1.3 - float(i) * dist/float(N - 1)) # Angstrom
        E = auTokJMol(float(energy)) / 1000.0 # MJ / mol

        xValues.append(r)
        yValues.append(E)

plt.figure(figsize=(6, 4))
plt.plot(xValues, yValues)

plt.xlim(-2.65, 0.79)
plt.ylim(-200, -196)

plt.title("Energy profile hydrogen dissociation")
plt.xlabel("r [Angstrom]")
plt.ylabel("E [MJ/mol]")

plt.show()

