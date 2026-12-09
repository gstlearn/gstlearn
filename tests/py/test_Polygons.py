# # Script in python

import gstlearn as gl

gl.defineDefaultSpace(gl.ESpaceType.RN, 2)
mydb = gl.Db.createFillRandom(ndat=30, nvar=3)
mypoly = gl.Polygons.createFromDb(mydb, dilate=0.05)
mypoly.display()
