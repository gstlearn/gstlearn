# # Script in python

import gstlearn as gl

gl.defineDefaultSpace(gl.ESpaceType.RN, 2)
nx = [70, 25]
dx = [1, 2]
x0 = [-40, 20]
mygridr = gl.DbGrid.create(nx, dx, x0, [20, 0])
mypointr = gl.Db()
mypointr.resetSamplingDb(mygridr, 0.01)
mypolyr = gl.Polygons.createFromDb(mypointr)
mypolyr.display()
