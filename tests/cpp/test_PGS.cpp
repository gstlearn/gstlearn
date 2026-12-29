/******************************************************************************/
/*                                                                            */
/*                            gstlearn C++ Library                            */
/*                                                                            */
/* Copyright (c) (2023) MINES Paris / ARMINES                                 */
/* Authors: gstlearn Team                                                     */
/* Website: https://gstlearn.org                                              */
/* License: BSD 3-clause                                                      */
/*                                                                            */
/*                                                                            */
/* This file is meant to demonstrate the process of using PGS                 */
/*                                                                            */
/******************************************************************************/
#include "geoslib_f.h"

#include "Enum/ECov.hpp"

#include "Basic/File.hpp"
#include "Basic/String.hpp"
#include "Covariances/KernelMatern.hpp"
#include "Db/Db.hpp"
#include "Db/DbStringFormat.hpp"
#include "LithoRule/RuleProp.hpp"
#include "Model/Constraints.hpp"
#include "Model/Model.hpp"
#include "Neigh/NeighUnique.hpp"
#include "PluriGaussian/CalcModelPGS.hpp"
#include "Simulation/CalcSimuPGS.hpp"
#include "Variogram/Vario.hpp"

using namespace gstlrn;

/****************************************************************************/
/*!
** Main Program for testing the sparse matrix algebra
**
*****************************************************************************/
int main(int argc, char* argv[])
{
  std::stringstream sfn;
  sfn << gslBaseName(__FILE__) << ".out";
  StdoutRedirect sr(sfn.str(), argc, argv);

  ASerializable::setPrefixName("test_PGS-");
  Id error = 0;
  Id ndim = 2;
  defineDefaultSpace(ESpaceType::RN, ndim);
  CovContext ctxt(1, 2, 1.);

  // Prepare the Discrete process with Discretized Option
  bool flagStationary = true;

  // Creating a Point Data base in the 1x1 square with 'nech' samples
  Id nech = 1000;
  Db* db = Db::createFromBox(nech, {0., 0.}, {1., 1.}, 432432);
  db->display(DbStringFormat(FLAG_STATS));

  // Create a Grid covering the area
  DbGrid* dbprop = DbGrid::create({100, 100}, {0.01, 0.01});

  // Setting constant global proportions
  VectorDouble props({0.2, 0.5, 0.3});
  Id nfac = static_cast<Id>(props.size());
  VectorString names = generateMultipleNames("Props", nfac);
  for (Id ifac = 0; ifac < nfac; ifac++)
    dbprop->addOneColumn(
      names[ifac], props[ifac], VectorDouble(), ERole::P, ifac);
  dbprop->display();

  // Creating the Model(s) of the Underlying GRF(s)
  double range1 = 0.2;
  Model* model1 = Model::createFromParam(ECov::MATERN, range1, 1., 1.);
  model1->display();
  (void)model1->dumpToNF("truemodel1.NF");

  double range2 = 0.3;
  Model* model2 = Model::createFromParam(ECov::EXPONENTIAL, range2, 1., 1.);
  model2->display();
  (void)model2->dumpToNF("truemodel2.NF");

  // Creating the Neighborhood
  NeighUnique* neighU = NeighUnique::create();
  neighU->display();

  // Creating the Rule
  Rule* rule = Rule::createFromNames({"S", "T", "F1", "F2", "F3"});
  rule->display();
  (void)rule->dumpToNF("truerule.NF");
  RuleProp* ruleprop;
  if (flagStationary)
    ruleprop = RuleProp::createFromRule(rule, props);
  else
    ruleprop = RuleProp::createFromRuleAndDb(rule, dbprop);

  // Perform a non-conditional simulation on the Db
  error = simpgs(nullptr, db, ruleprop, model1, model2, neighU);
  db->setLocator(db->getLastColID(), ELoc::Z, 0);
  (void)db->dumpToNF("simupgs.NF");
  db->display(DbStringFormat(FLAG_STATS));

  // Design of several VarioParams
  Id nlag1 = 19;
  DirParam dirparam1(nlag1, 0.5 / nlag1);
  VarioParam varioparam1;
  varioparam1.addDir(dirparam1);

  Id nlag2 = 3;
  DirParam dirparam2(nlag2, 0.1);
  VarioParam varioparam2;
  varioparam2.addDir(dirparam2);

  //=====================================================
  // Determination of the variogram of the Underlying GRF
  //=====================================================
  mestitle(1, "Determination of the variogram of the Underlying GRF");
  Vario* vario = variogram_pgs(db, &varioparam1, ruleprop, false);
  vario->display();

  // Defining constraints (sum of sills is 1) for next fits
  Constraints constraints;
  constraints.addItemFromParamId(
    EConsElem::PARAM, 0, 0, 0, EConsType::EQUAL, 2.5);
  constraints.setConstantSillValue(1.);
  VectorECov covs{ECov::MATERN, ECov::EXPONENTIAL};

  // Extracting the variogram of the First GRF and fitting it
  Vario vario1(*vario);
  vario1.resetReduce({0}, VectorInt(), true);
  vario1.display();
  Model modelPGS1(ctxt);
  modelPGS1.fit(&vario1, covs, constraints);
  modelPGS1.display();
  (void)vario1.dumpToNF("variopgs1.NF");
  (void)modelPGS1.dumpToNF("modelfitpgs1.NF");

  // Extracting the variogram of the Second GRF and fitting it
  Vario vario2(*vario);
  vario2.resetReduce({1}, VectorInt(), true);
  vario2.display();
  Model modelPGS2(ctxt);
  modelPGS2.fit(&vario2, covs, constraints);
  modelPGS2.display();
  (void)vario2.dumpToNF("variopgs2.NF");
  (void)modelPGS2.dumpToNF("modelfitpgs2.NF");

  //==================================
  // Determination of the Optimal Rule
  //==================================
  mestitle(1, "Determination of the Optimal Rule");
  RuleProp* ruleprop2;
  if (flagStationary)
    ruleprop2 = RuleProp::createFromRule(nullptr, props);
  else
    ruleprop2 = RuleProp::createFromDb(dbprop, VectorDouble());

  auto sortedRules = ruleprop2->fit(db, &varioparam2, 2, false, true);
  const auto rule2 = sortedRules[0];
  rule2.display();
  (void)rule2.dumpToNF("ruleFit.NF");

  //===========================================================
  // Determination of the Reconstructed Variogram of Indicators
  //===========================================================
  mestitle(1, "Determination of the Reconstructed Variogram of Indicators");
  Vario* varioDerived =
    model_pgs(db, &varioparam1, ruleprop2, &modelPGS1, &modelPGS2);
  varioDerived->dumpToNF("modelpgs.NF");
  varioDerived->display();

  Vario varioIndic(varioparam1);
  varioIndic.computeIndic(db, ECalcVario::VARIOGRAM);
  (void)varioIndic.dumpToNF("varioindic.NF");

  delete db;
  delete dbprop;
  delete neighU;
  delete rule;
  delete ruleprop;
  delete ruleprop2;
  delete model1;
  delete model2;
  delete vario;
  delete varioDerived;

  return static_cast<int>(error);
}
