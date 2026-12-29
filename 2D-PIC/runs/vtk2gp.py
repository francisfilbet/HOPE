"""Conversion des sorties VTK du 2D-PIC au format gnuplot.

usage, depuis le dossier d'un test :
    /opt/local/bin/python3.12 ../vtk2gp.py <num> [<num> ...]

Pour chaque numero <num>, lit rho<num>.vtk (STRUCTURED_GRID 2D) et ecrit rho<num>.dat :
colonnes x, y, rho, un bloc par ligne du maillage ; NaN hors du domaine (valeur -1e12 du VTK).
"""
import sys
import numpy as np


def read_vtk2d(path):
    with open(path) as fh:
        lines = fh.read().split("\n")
    i_dim = next(i for i, l in enumerate(lines) if l.startswith("DIMENSIONS"))
    nx, ny = map(int, lines[i_dim].split()[1:3])
    n = nx * ny
    i_pts = next(i for i, l in enumerate(lines) if l.startswith("POINTS")) + 1
    i_val = next(i for i, l in enumerate(lines) if l.startswith("LOOKUP_TABLE")) + 1
    pts = np.array(" ".join(lines[i_pts:i_pts + n]).split(), float).reshape(ny, nx, 3)
    val = np.array(lines[i_val:i_val + n], float).reshape(ny, nx)
    return pts, np.where(val < -1e10, np.nan, val)


if __name__ == "__main__":
    for num in sys.argv[1:]:
        pts, v = read_vtk2d(f"rho{int(num):04d}.vtk")
        with open(f"rho{int(num):04d}.dat", "w") as out:
            for j in range(v.shape[0]):
                for i in range(v.shape[1]):
                    out.write(f"{pts[j, i, 0]:.6f} {pts[j, i, 1]:.6f} {v[j, i]:.6g}\n")
                out.write("\n")
        print(f"rho{int(num):04d}.vtk -> rho{int(num):04d}.dat")
