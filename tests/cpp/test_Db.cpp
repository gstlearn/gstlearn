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
#include "Enum/ECst.hpp"

#include "API/SPDE.hpp"
#include "Basic/File.hpp"
#include "Basic/OptCst.hpp"
#include "Basic/VectorHelper.hpp"
#include "Db/Db.hpp"
#include "Db/DbGrid.hpp"
#include "Db/DbStringFormat.hpp"
#include "Model/Model.hpp"

using namespace gstlrn;

/****************************************************************************/
/*!
 ** Main Program
 **
 ** This program is meant to check the manipulation of the Db
 **
 *****************************************************************************/
int main(int argc, char* argv[])
{
  std::stringstream sfn;
  sfn << gslBaseName(__FILE__) << ".out";
  StdoutRedirect sr(sfn.str(), argc, argv);

  ASerializable::setPrefixName("test_Db-");
  int mode = 0;

  ////////////////////////////
  // Testing the selections //
  ////////////////////////////

  if (mode == 0 || mode == 1)
  {
    mestitle(0, "Testing selection management");
    // Creating the Grid Rotated Db
    DbGrid* grid = DbGrid::create({6, 4}, {1., 2.}, {10., 20.}, {10., 0.});
    auto nech = grid->getNSample();

    // Creating the Model
    Model* model = Model::createFromParam(
      ECov::CUBIC, 0., 1., 1., {10., 45.}, MatrixSymmetric(), {30., 0.});

    // First selection generated with Bernoulli (proba=0.6)
    VectorDouble sel1 = VH::simulateBernoulli(nech, 0.6);
    printVector(sel1, "sel1", true, true);
    (void)grid->addSelection("Sel1", sel1);

    // Second selection generated with Bernoulli (proba=0.4) combined with previous one
    VectorDouble sel2 = VH::simulateBernoulli(nech, 0.4);
    printVector(sel2, "sel2", true, true);
    (void)grid->addSelection("Sel2", sel2, "and");

    // Retrieve resulting selection for check
    VectorDouble sel3 = grid->getSelections();
    printVector(sel3, "sel1 && sel2", true, true);

    // Testing Filters on Db printout (only Statistics on the variables "Sel*")
    grid->display(DbStringFormat(FLAG_VARS | FLAG_STATS, {"Sel*"}));

    // Creating a Selection by setting individual values
    OptCst::define(ECst::NTROW, -1);
    (void)grid->addSelection("mySel");
    grid->setValue("mySel", 12, 0.);
    grid->setValue("mySel", 19, 0.);
    grid->display(DbStringFormat(FLAG_VARS | FLAG_ARRAY));

    delete grid;
    delete model;
  }

  //////////////////////////////////
  // Testing getRanks() functions //
  //////////////////////////////////

  if (mode == 0 || mode == 2)
  {
    mestitle(0, "Testing Db::getRanks functions");
    Id ndim = 2;
    Id ndat = 15;
    auto* db = Db::createFillRandom(ndat, ndim, 0, 0, 0, 0., 0.3);
    db->display(DbStringFormat(FLAG_ARRAY, VectorString(), VectorInt(), false));

    printVector(
      db->getRankAbsoluteToRelativeVec(),
      "Vector of Relative ranks of active samples", true, true);

    printVector(
      db->getRankRelativeToAbsoluteVec(),
      "Vector of Absolute ranks of active samples", true, true);
    delete db;
  }

  ///////////////////////
  // Testing db_reduce //
  ///////////////////////

  if (mode == 0 || mode == 3)
  {
    mestitle(0, "Testing db_reduce facility");
    Id nvar = 3;
    Id ndim = 2;
    Id ndat = 15;
    VectorDouble hetero(nvar, 0.1);
    auto* db = Db::createFillRandom(ndat, ndim, nvar, 0, 0, 0., 0.1, hetero);
    db->display(DbStringFormat(FLAG_ARRAY, VectorString(), VectorInt(), false));
    VectorString names = {"z-1", "z-3"};
    VectorInt ranks = VH::sequence(5., 3, 1);
    Db* dbaux;

    message("\n---> Reducing by:\n");
    message(" - selecting some variables (z-1 and z-3)\n");
    message(" - suppressing masked samples\n");
    dbaux = Db::createReduce(db, names);
    dbaux->display(
      DbStringFormat(FLAG_ARRAY, VectorString(), VectorInt(), false));
    delete dbaux;

    message("\n---> Reducing by:\n");
    message(" - selecting some variables (z-1 and z-3)\n");
    message(
      " - selecting some sample ranks (5 samples starting from rank 3)\n");
    dbaux = Db::createReduce(db, names, ranks);
    dbaux->display(
      DbStringFormat(FLAG_ARRAY, VectorString(), VectorInt(), false));
    delete dbaux;

    message("\n---> Reducing by:\n");
    message(" - selecting some variables (z-1 and z-3)\n");
    message(" - selecting only samples where all variables are defined\n");
    dbaux = Db::createReduce(db, names, VectorInt(), true);
    dbaux->display(
      DbStringFormat(FLAG_ARRAY, VectorString(), VectorInt(), false));
    delete dbaux;

    delete db;
  }

  ///////////////////////////////
  // Testing operator overload //
  ///////////////////////////////
  if (mode == 0 || mode == 4)
  {
    mestitle(0, "Testing operator overload");
    Id nvar = 3;
    Id ndim = 2;
    Id ndat = 15;
    VectorDouble hetero(nvar, 0.1);
    auto* db = Db::createFillRandom(ndat, ndim, nvar, 0, 0, 0., 0.1, hetero);
    VectorString names = {"z-1", "z-3"};
    db->display(DbStringFormat(FLAG_ARRAY, VectorString(), VectorInt(), false));
    double value = (*db)(3, "z-1");
    message("Initial Value = %f\n", value);
    (*db)(3, "z-1") = 12.;
    db->display(DbStringFormat(FLAG_ARRAY, VectorString(), VectorInt(), false));

    // Testing invalid answers
    value = (*db)(3000, "z-1");
    messerr("Previous statement is an error");
    value = (*db)(3, "stupid");
    messerr("Previous statement is an error");

    (*db)(30000, "z-1") = 12.;
    messerr("Previous statement is an error");
    (*db)(3, "stupid") = 12.;
    messerr("Previous statement is an error");
    delete db;
  }

  ////////////////////////////////////
  // Testing printout of Statistics //
  ////////////////////////////////////
  if (mode == 0 || mode == 4)
  {
    mestitle(0, "Testing getStatsAsTable facility");
    Id ndat = 100;
    auto* db = Db::createFillRandom(ndat, 2, 3, 0, 0, 0., 0.2, {0.1, 0.2, 0.1});

    db->getStatsAsTable({"x-1", "z*"}).display();
  }

  ///////////////////////////////////////////////
  // Testing printout of Statistics by Category//
  ///////////////////////////////////////////////
  if (mode == 0 || mode == 5)
  {
    mestitle(0, "Testing getStatsByCategoryAsTable facility");
    Id ndat = 100;
    auto* db = Db::createFillRandom(ndat, 2, 1, 0, 3);

    db->getStatsByCategoryAsTable("z", "code").display();
  }

  ///////////////////////////////////////////////
  // Testing the managment of Db through ColID //
  ///////////////////////////////////////////////
  if (mode == 0 || mode == 6)
  {
    mestitle(0, "Testing the managment of Db through ColID");
    auto namconv = NamingConvention("NamConv");

    auto ndat = 6;
    auto* db = Db::createFillRandom(ndat, 2, 1, 1);
    auto colid = db->addOneColumn("toto", 3.);
    // Next display gives the status right after the creation
    db->display();
    // Clearly the column named "toto" is located in position 5 (0-based)
    auto icol = db->getColumnIndex("toto");
    message("Variable 'toto' is located in Column %d (0-based)\n", icol);
    // We now delete the column named 'f'
    db->deleteColumn("f");
    // This changes the column order as shown below
    db->display();

    // Modification of the contents of Column 'toto' in the Data Base
    db->setValue(colid, 2, -200.); // using ColID directly
    db->setValue("toto", 3, -300.); // By name

    // Let us check the result
    db->getContentsAsTable().display();

    // Checking messages in case of wrong usages
    messerr("--> Error must be issued: unknown sample index");
    db->setValue(colid, ndat, -5.);
    messerr("--> Error must be issued: unknown column name");
    db->setValue("titi", 0, -6);
    messerr("--> Error must be issued: unknown column index");
    db->setValue(100, 0, -7.);

    namconv.setOneColumn(db, colid, String());
    db->display();
  }

  return 0;
}
