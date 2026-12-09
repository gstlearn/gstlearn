/******************************************************************************/
/*                                                                            */
/*                            gstlearn C++ Library                            */
/*                                                                            */
/* Copyright (c) (2023) MINES Paris / ARMINES                                 */
/* Authors: gstlearn Team                                                     */
/* Website: https://gstlearn.org                                              */
/* License: BSD 3-clause                                                      */
/*                                                                            */
/******************************************************************************/
#include "Basic/ASerializable.hpp"
#include "Db/Db.hpp"
#include "Db/DbGrid.hpp"
#include "Polygon/Polygons.hpp"
#include "Space/ASpaceObject.hpp"
#include "geoslib_define.h"

using namespace gstlrn;

int main(int argc, char* argv[])
{
  // Unless you test a specific feature, bring it to its minimal expansion
  // e.g. the few lines below
  std::stringstream sfn;
  sfn << gslBaseName(__FILE__) << ".out";
  StdoutRedirect sr(sfn.str(), argc, argv);
  ASerializable::setPrefixName("test_a_template-");

  defineDefaultSpace(ESpaceType::RN, 2);
  Db* mygridr = DbGrid::create({70, 25}, {1, 2}, {-40, 20}, {20, 0});
  Db* mypointr = Db::create();
  mypointr->resetSamplingDb(mygridr, 0.01);
  Polygons* mypolyr = Polygons::createFromDb(mypointr);
  mypolyr->display();
  delete mygridr;
  delete mypointr;
  delete mypolyr;
  return 0;
}
