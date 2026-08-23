Nsteps = 200 # Number of completed simulation steps
Nmol = 20
auToAngstrom = 0.529177249
with open("h2o_bomd.pos", "r") as posFile:
    with open("h2o_bomd.xyz", "w") as xyzFile:
        for i in range(0, Nsteps):
            header = posFile.readline()
            xyzFile.writelines([f"{Nmol * 3}\r\n"])
            xyzFile.writelines([header])
            for j in range(0, Nmol):
                h1 = posFile.readline().split()
                o = posFile.readline().split()
                h2 = posFile.readline().split()

                if len(h1) >=3 and len(o) >=3 and len(h2) >= 3:
                    h1x = float(h1[0]) * auToAngstrom
                    h1y = float(h1[1]) * auToAngstrom
                    h1z = float(h1[2]) * auToAngstrom

                    ox = float(o[0]) * auToAngstrom
                    oy = float(o[1]) * auToAngstrom
                    oz = float(o[2]) * auToAngstrom

                    h2x = float(h2[0]) * auToAngstrom
                    h2y = float(h2[1]) * auToAngstrom
                    h2z = float(h2[2]) * auToAngstrom

                    xyzFile.writelines([f"H {h1x} {h1y} {h1z}\r\n"])
                    xyzFile.writelines([f"O {ox} {oy} {oz}\r\n"])
                    xyzFile.writelines([f"H {h2x} {h2y} {h2z}\r\n"])
            xyzFile.writelines(["\r\n"])

