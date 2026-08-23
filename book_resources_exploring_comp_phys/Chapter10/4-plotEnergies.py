import matplotlib.pyplot as plt

searchString = "highest occupied, lowest unoccupied level (ev):"

homoValues = []
lumoValues = []
diffValues = []
tValues = []

timeIndex = 0
with open("out.txt", "r") as dataFile:
    for line in dataFile:
        if searchString in line:
            line = line.replace(searchString, "")
            energies = line.split()
            if len(energies) >= 2:
                Ehomo = float(energies[0]) 
                Elumo = float(energies[1])
                Ediff = Elumo - Ehomo

                print(f"Index {timeIndex}: {Ehomo}; {Elumo}; {Ediff}")

                homoValues.append(Ehomo) # eV
                lumoValues.append(Elumo) # eV
                diffValues.append(Ediff) # eV

                tValues.append(timeIndex) # Index
                timeIndex = timeIndex + 1

plt.figure(figsize=(6, 4))
plt.plot(tValues, lumoValues, label="LUMO")
plt.plot(tValues, homoValues, label="HOMO")
plt.plot(tValues, diffValues, label="LUMO-HOMO gap")

plt.legend(loc="upper right")
plt.title("HOMO, LUMO, and LUMO-HOMO gap")
plt.xlabel("t")
plt.ylabel("E [eV]")

plt.show()

