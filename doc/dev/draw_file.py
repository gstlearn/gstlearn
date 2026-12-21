# This script is meant to visualize any serialized object
# from the current Directory

import sys

import matplotlib

matplotlib.use("Qt5Agg")

import gstlearn as gl
import gstlearn.plot as gp
import matplotlib.pyplot as plt
from numpy._core.defchararray import isnumeric


def getVariableNames(db, ranks):
    names = []
    for i in ranks:
        if isnumeric(i):
            name = db.getName(int(i))
        else:
            name = i
        names.append(name)
    return names


def checkValidPointer(pointer):
    if not pointer:
        print(" ")
        print("The object has not been read correctly")
        print("Procedure is stopped")
        exit()


args = sys.argv
nargs = len(args)
if nargs < 2:
    print("This script should be called according to the following syntax:")
    print("  draw_file.py filename [ranks]")
    print("- filename: Name of the Serialized file")
    print("- ranks: list of ranks")
    exit()
filename = args[1]
fileaux = ""
if nargs > 2:
    fileaux = args[2]
ranks = args[2:nargs]
verbose = False

# Get the Type of the File and stop if returned empty (file not found)
filetype = gl.ASerializable.getFileIdentity(filename, verbose)
if filetype == "":
    exit()

if filetype == "Db":
    db = gl.Db.createFromNF(filename, verbose)
    checkValidPointer(db)
    if len(ranks) > 0:
        varnames = getVariableNames(db, ranks)
    if len(ranks) == 0:
        name = db.getName(db.getLastColumn())
        flagDb = True
    elif len(ranks) == 1:
        name = varnames[0]
        flagDb = True
    elif len(ranks) == 2:
        nameX = varnames[0]
        nameY = varnames[1]
        flagDb = False
    else:
        print("Number of Variable ranks should be 0, 1 or 2")
        exit()
    if flagDb:
        gp.symbol(db, name)
        gp.decoration(title=name)
        plt.show()
    else:
        gp.correlation(db, nameX, nameY, asPoint=True)
        plt.show()

elif filetype == "DbGrid":
    dbgrid = gl.DbGrid.createFromNF(filename, False)
    checkValidPointer(dbgrid)
    if len(ranks) > 0:
        varnames = getVariableNames(dbgrid, ranks)
    if len(ranks) == 0:
        name = dbgrid.getLastColID().getName()
        flagDb = True
    elif len(ranks) == 1:
        name = varnames[0]
        flagDb = True
    elif len(ranks) == 2:
        nameX = varnames[0]
        nameY = varnames[1]
        flagDb = False
    else:
        print("Number of Variable rank should be 0, 1 or 2")
        exit()

    if flagDb:
        if dbgrid.getNDim() > 1:
            gp.raster(dbgrid, name, version=0, flagLegend=True, legendName="")
            gp.decoration(title=name)
            plt.show()
        else:
            gp.grid1D(dbgrid, name)
            gp.decoration(title=name)
            plt.show()
    else:
        gp.correlation(dbgrid, nameX, nameY, asPoint=False, bins=100, cmin=1)
        plt.show()

elif filetype == "Vario":
    vario = gl.Vario.createFromNF(filename, False)
    checkValidPointer(vario)
    filetaux = gl.ASerializable.getFileIdentity(fileaux, verbose)

    if filetaux == "Model":
        model = gl.Model.createFromNF(fileaux, False)
        checkValidPointer(model)
        gp.varmod(vario, model)
        plt.show()
    else:
        gp.variogram(vario, idir=-1, ivar=-1, jvar=-1)
        plt.show()

elif filetype == "Model":
    model = gl.Model.createFromNF(filename, False)
    checkValidPointer(model)
    filetaux = gl.ASerializable.getFileIdentity(fileaux, verbose)

    if filetaux == "Vario":
        vario = gl.Vario.createFromNF(fileaux, False)
        checkValidPointer(vario)
        gp.varmod(vario, model)
        plt.show()
    else:
        gp.model(model)
        plt.show()

elif filetype == "Rule":
    rule = gl.Rule.createFromNF(filename, False)
    checkValidPointer(rule)
    gp.rule(rule)
    plt.show()

elif filetype == "Table":
    table = gl.Table.createFromNF(filename, False)
    checkValidPointer(table)
    gp.table(table, ranks)
    gp.decoration(title=filename)
    plt.show()

elif filetype == "Polygon":
    poly = gl.Polygons.createFromNF(filename, False)
    checkValidPointer(poly)
    gp.polygon(poly, colorPerSet=True, flagFace=False)
    plt.show()

elif filetype == "MeshETurbo":
    mesh = gl.MeshETurbo.createFromNF(filename, False)
    checkValidPointer(mesh)
    gp.mesh(mesh, flagEdge=True, flagApex=True)
    plt.show()

else:
    print("This type of file is UNKNOWN in draw_file:", filetype)
