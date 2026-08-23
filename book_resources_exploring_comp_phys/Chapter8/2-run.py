import subprocess

N = 50
dist = 8.0 # a.u.
initDensStr = 'initial_density = "density.bin"'
with open("template.txt", "r") as templateFile:
    templateString = templateFile.read(-1)
    for i in range(0, N):
        # Calculate new position for the hydrogen
        pos = 1.3 - float(i)*dist/float(N-1) # a.u.

        # Insert new position and initial density load instruction
        ergoInput = templateString.replace("{pos}", f"{pos}")
        if i != 0:
            ergoInput = ergoInput.replace("{initdens}", f"{initDensStr}")
        else:
            ergoInput = ergoInput.replace("{initdens}", "")

        # Save the input file and run it in ErgoSCF
        print(f"******** Running {i+1} of {N} ********")
        runFileName = f"runErgo{i}.inp"
        with open(runFileName, "w") as runFile:
            runFile.write(ergoInput)
        subprocess.run(["ergo", runFileName], check=True)

