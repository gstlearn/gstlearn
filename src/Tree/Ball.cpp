/******************************************************************************/
/*                                                                            */
/*                            gstlearn C++ Library                            */
/*                                                                            */
/* Copyright (c) (2023) MINES PARIS / ARMINES                                 */
/* Authors: gstlearn Team                                                     */
/* Website: https://github.com/gstlearn                                       */
/* License: BSD 3 clauses                                                     */
/*                                                                            */
/******************************************************************************/
#include "Tree/Ball.hpp"
#include "Basic/Law.hpp"
#include "Basic/VectorHelper.hpp"
#include "Db/Db.hpp"
#include "Db/RankHandler.hpp"
#include "Mesh/AMesh.hpp"
#include "Space/SpacePoint.hpp"
#include "Tree/ball_algorithm.h"
#include "geoslib_define.h"

namespace gstlrn
{
  /**
   * @brief Construct a new Ball tree object
   *
   * @param dbin  Input database
   * @param dbout Output database (appended to input) (can be null)
   * @param leaf_size Number of elements in the leafs of the Ball tree
   * @param all_available True if samples are available for selection at the beginning (True by default)
   * @param default_distance_function 1 for Euclidean distance, 2 for Manhattan
   * @param useSel True if only the selected samples of dbin are used to build the Ball tree
   */
  Ball::Ball(
    const Db* dbin,
    const Db* dbout,
    Id leaf_size,
    bool all_available,
    Id default_distance_function,
    bool useSel)
    : _tree()
  {
    Id n_samples;
    Id n_features;
    auto internal =
      _getInformationFromDb(dbin, dbout, useSel, &n_samples, &n_features);
    if (internal.empty()) return;

    _tree = t_btree(
      std::move(internal), n_samples, n_features, all_available, leaf_size,
      default_distance_function);
  }

  /**
   * @brief Construct a new Ball tree object based on the barycenters of the meshes
   *
   * @param mesh  AMesh description
   * @param leaf_size Number of elements in the leafs of the Ball tree
   * @param all_available True if samples are available for selection at the beginning
   * @param default_distance_function 1 for Euclidean distance, 2 for Manhattan
   */
  Ball::Ball(
    const AMesh* mesh,
    Id leaf_size,
    bool all_available,
    Id default_distance_function)
  {
    Id n_samples;
    Id n_features;
    auto internal = _getInformationFromMesh(mesh, &n_samples, &n_features);
    if (internal.empty()) return;

    _tree = t_btree(
      std::move(internal), n_samples, n_features, all_available, leaf_size,
      default_distance_function);
  }

  /**
   * @brief Construct a new Ball tree object
   *
   * @param db  Input database
   * @param leaf_size Number of elements in the leafs of the Ball tree
   * @param all_available True if samples are available for selection at the beginning (True by default)
   * @param default_distance_function 1 for Euclidean distance, 2 for Manhattan
   * @param useSel True if only the selected samples of dbin are used to build the Ball tree
   */
  void Ball::init(
    const Db* db,
    Id leaf_size,
    bool all_available,
    Id default_distance_function,
    bool useSel)
  {
    Id n_samples;
    Id n_features;
    auto internal =
      _getInformationFromDb(db, nullptr, useSel, &n_samples, &n_features);
    if (internal.empty()) return;

    _tree = t_btree(
      std::move(internal), n_samples, n_features, all_available, leaf_size,
      default_distance_function);
  }

  void Ball::initByCoords(
    const std::vector<SpacePoint>& points,
    Id leaf_size,
    Id default_distance_function)
  {
    Id n_samples;
    Id n_features;
    auto internal = _getInformationFromCoords(points, &n_samples, &n_features);
    if (internal.empty()) return;

    _tree = t_btree(
      std::move(internal), n_samples, n_features, true, leaf_size,
      default_distance_function);
  }

  KNN Ball::queryAsVVD(const VectorVectorDouble& test, Id n_neighbors)
  {
    KNN knn;
    if (test.empty()) return knn;
    Id n_samples = static_cast<Id>(test[0].size());
    Id n_features = static_cast<Id>(test.size());
    MatrixT<double> internal(n_samples, n_features);
    // transpose
    for (Id i = 0; i < n_samples; ++i)
    {
      for (Id j = 0; j < n_features; ++j)
      {
        internal(i, j) = test[j][i];
      }
    }
    (void)knn.btree_query(_tree, internal, n_samples, n_features, n_neighbors);
    return knn;
  }

  KNN Ball::queryOne(const double* test, Id n_features, Id n_neighbors)
  {
    KNN knn;
    MatrixT<double> internal(1, n_features);
    for (Id i = 0; i < n_features; ++i)
    {
      internal(0, i) = test[i];
    }
    (void)knn.btree_query(_tree, internal, 1, n_features, n_neighbors);
    return knn;
  }

  KNN Ball::queryOneAsVD(const VectorDouble& test, Id n_neighbors)
  {
    KNN knn;
    Id n_features = static_cast<Id>(test.size());
    MatrixT<double> internal(1, n_features);
    for (Id i = 0; i < n_features; ++i)
    {
      internal(0, i) = test[i];
    }
    (void)knn.btree_query(_tree, internal, 1, n_features, n_neighbors);
    return knn;
  }

  Id Ball::querySpacePoint(
    Id n_neighbors,
    const SpacePoint& pt,
    VectorInt& ranks)
  {
    // Reuse the member query matrix and KNN instance just like queryClosest.
    const VectorDouble& test = pt.getCoords();
    Id n_features = static_cast<Id>(test.size());
    _query.resize(1, n_features);
    for (Id i = 0; i < n_features; ++i)
    {
      _query(0, i) = test[i];
    }

    if (_knn.btree_query(_tree, _query, 1, n_features, n_neighbors))
    {
      ranks.clear();
      return 1;
    }

    // Read each neighbor explicitly with getIndex to mirror queryClosest.
    ranks.resize(n_neighbors);
    for (Id i = 0; i < n_neighbors; ++i)
    {
      ranks[i] = _knn.getIndex(0, i);
    }

    return 0;
  }

  KNN Ball::queryOneAsVDFromSP(const SpacePoint& Pt, Id n_neighbors)
  {
    KNN knn;
    Id n_features = static_cast<Id>(Pt.getNDim());
    MatrixT<double> internal(1, n_features);
    for (Id i = 0; i < n_features; ++i)
    {
      internal(0, i) = Pt.getCoord(i);
    }
    (void)knn.btree_query(_tree, internal, 1, n_features, n_neighbors);
    return knn;
  }

  VectorInt Ball::getIndices(const SpacePoint& Pt, Id n_neighbors)
  {
    KNN knn = queryOneAsVDFromSP(Pt, n_neighbors);
    return {knn.getIndices(0).begin(), knn.getIndices(0).end()};
  }

  Id Ball::queryClosest(const VectorDouble& test)
  {
    Id n_features = static_cast<Id>(test.size());
    _query.resize(1, n_features);
    for (Id i = 0; i < n_features; ++i)
    {
      _query(0, i) = test[i];
    }
    if (_knn.btree_query(_tree, _query, 1, n_features, 1)) return ITEST;
    return _knn.getIndex(0, 0);
  }

  void Ball::queryRadiusInPlace(
    const VectorDouble& test,
    double radius,
    VectorInt& indices) const
  {
    indices.clear();
    constvect pt(test.data(), test.size());
    _tree.query_radius_depth_first(0, pt, radius, indices);
  }

  Id Ball::queryOneInPlace(
    const VectorDouble& test,
    Id n_neighbors,
    VectorInt& indices,
    VectorDouble& distances,
    Id rank)
  {
    KNN knn;
    Id n_features = static_cast<Id>(test.size());
    MatrixT<double> internal(1, n_features);
    for (Id i = 0; i < n_features; ++i)
    {
      internal(0, i) = test[i];
    }
    return knn.btree_query_inPlace(
      _tree, internal, 1, n_features, n_neighbors, rank, indices, distances);
  }

  /**
   * @brief Ask for information regarding the Ball Tree organization
   *
   * @param level Level of details
   *              -1 Just the general volumetry information
   *               0 List of the different nodes
   *               1 List of Leaves and attached list of samples
   */
  void Ball::display(Id level) const
  {
    _tree.display(level);
  }

  Id Ball::setAvailable(Id rank, bool status)
  {
    if (empty()) return 1;
    if (rank < 0 || rank >= _tree.n_samples) return 1;
    _tree.available[rank] = status;
    return 0;
  }

  Id Ball::resetAvailable(bool status)
  {
    if (empty()) return 1;
    for (Id i = 0, n = _tree.n_samples; i < n; i++) _tree.available[i] = status;
    return 0;
  }

  /**
   * @brief Construct a matrix with covering dbin and dbout (optional)
   * - the number of columns is equal to nb_neigh+1
   * - the number of rows is equal to the number of active (non masked) samples
   *
   * @param dbin First Db structure
   * @param dbout Second Db structure (can be nullptr)
   * @param nb_neigh Number of neighbors to consider
   * @param flagShuffle True if the samples are considered in random order
   * @param verbose   Verbose flag
   * @param leaf_size   Size of the leafs in the Ball tree
   * @param default_distance_function   Distance function (1 for Euclidean, 2 for Manhattan)
   * @param likelihood    True if the function is called for likelihood calculation (not used yet)
   * @return MatrixT<Id>
   */
  MatrixT<Id> findNN(
    const Db* dbin,
    const Db* dbout,
    Id nb_neigh,
    bool flagShuffle,
    bool verbose,
    Id leaf_size,
    Id default_distance_function,
    bool likelihood)
  {
    DECLARE_UNUSED(likelihood)
    MatrixT<Id> mat;

    // Preliminary checks
    Id ndim = 0;
    if (dbin != nullptr)
    {
      if (ndim > 0 && ndim != dbin->getNDim())
      {
        messerr(
          "Dbin(%d) and Dbout(%d) should have the same dimension", ndim,
          dbin->getNDim());
        return mat;
      }
      ndim = dbin->getNDim();
    }
    if (dbout != nullptr)
    {
      if (ndim > 0 && ndim != dbout->getNDim())
      {
        messerr(
          "Dbin(%d) and Dbout(%d) should have the same dimension", ndim,
          dbout->getNDim());
        return mat;
      }
      ndim = dbout->getNDim();
    }
    if (ndim <= 0)
    {
      messerr("Dbin and Dbout should have at least one dimension");
      return mat;
    }

    // Creating the Ball tree
    Ball ball(dbin, dbout, leaf_size, false, default_distance_function);
    if (verbose) ball.display(1);

    // Dimensioning the output matrix
    nb_neigh = MIN(nb_neigh, ball.getNSample());
    Id n1 = dbin->getNSample(true);
    Id n2 = (dbout != nullptr) ? dbout->getNSample(true) : 0;
    Id shift = (dbin != nullptr) ? dbin->getNSample(false) : 0;
    mat.resize(n1 + n2, nb_neigh);

    // Loop on the samples for the FNN search
    // TODO[space]: Default space is used here!
    SpacePoint pt;
    VectorInt ranks;
    VectorInt neighs(nb_neigh);
    VectorDouble distances(nb_neigh);
    int irel = 0;

    if (verbose)
    {
      mestitle(1, "List of Neighbors for NN search");
      message("All samples ranks are given in Absolute mode\n");
    }

    Id nech = dbin->getNSample(false);
    ranks = (flagShuffle) ? law_random_path(nech) : VH::sequence(nech);
    for (Id jech = 0; jech < nech; jech++)
    {
      Id iech = ranks[jech];
      if (!dbin->isActive(iech)) continue;
      dbin->getSampleAsSPInPlace(pt, iech);
      (void)ball.queryOneInPlace(
        pt.getCoordsUnprotected(), nb_neigh - 1, neighs, distances);
      for (Id i = 0; i < nb_neigh - 1; i++) mat(irel, i + 1) = neighs[i];
      mat(irel, 0) = iech;
      ball.setAvailable(
        iech, true); // Provide absolute ranks (even when selection is present)

      if (verbose)
      {
        message("For Db_1 %3d :", iech);
        printElement(iech, "");
        printVector(neighs, "", true, false);
      }
      irel++;
    }

    if (dbout != nullptr)
    {
      nech = dbout->getNSample(false);
      ranks = (flagShuffle) ? law_random_path(nech) : VH::sequence(nech);
      for (Id jech = 0; jech < nech; jech++)
      {
        Id iech = ranks[jech];
        if (!dbout->isActive(iech)) continue;
        dbout->getSampleAsSPInPlace(pt, iech);
        ball.setAvailable(
          iech + shift,
          true); // Provide absolute ranks (even when selection is present)
        (void)ball.queryOneInPlace(
          pt.getCoordsUnprotected(), nb_neigh, neighs, distances);
        for (Id i = 0; i < nb_neigh; i++) mat(irel, i) = neighs[i];

        if (verbose)
        {
          message("For Db_2 %3d :", iech + shift);
          printVector(neighs, "", true, false);
        }
        irel++;
      }
    }

    // Ultimate check
    if (irel != n1 + n2)
    {
      messerr(
        "In function findNN: irel(%d) should be equal to n1+n2(i.e. %d + %d)",
        irel, n1, n2);
      mat.clear();
    }

    if (verbose) message("\n");
    return mat;
  }

  MatrixT<double> Ball::_getInformationFromDb(
    const Db* dbin,
    const Db* dbout,
    bool useSel,
    Id* n_samples,
    Id* n_features)
  {
    VectorDouble oneColumn;
    Id ncol = dbin->getNLoc(ELoc::X);
    Id nrowtot = dbin->getNSample(useSel);
    if (dbout != nullptr)
    {
      if (ncol != dbout->getNLoc(ELoc::X))
      {
        messerr("'dbin' and 'dbout' should share the same space dimension");
        return {};
      }
      nrowtot += dbout->getNSample(useSel);
    }

    // Core allocation
    MatrixT<double> internal(nrowtot, ncol);

    // Loading the information from dbin
    Id ns = 0;
    if (dbin != nullptr)
    {
      Id nrow = dbin->getNSample(useSel);
      for (Id icol = 0; icol < ncol; icol++)
      {
        oneColumn = dbin->getVecCoordinate(icol, useSel);
        for (Id irow = 0; irow < nrow; irow++)
          internal(ns + irow, icol) = oneColumn[irow];
      }
      ns += nrow;
    }

    // Loading information from dbout
    if (dbout != nullptr)
    {
      Id nrow = dbout->getNSample(useSel);
      for (Id icol = 0; icol < ncol; icol++)
      {
        oneColumn = dbout->getVecCoordinate(icol, useSel);
        for (Id irow = 0; irow < nrow; irow++)
          internal(ns + irow, icol) = oneColumn[irow];
      }
      ns += nrow;
    }

    *n_samples = ns;
    *n_features = ncol;
    return internal;
  }

  MatrixT<double> Ball::_getInformationFromCoords(
    const std::vector<SpacePoint>& points,
    Id* n_samples,
    Id* n_features)
  {
    if (points.empty())
    {
      *n_samples = 0;
      *n_features = 0;
      return {};
    }

    Id ncol = points[0].getNDim();
    Id nrowtot = static_cast<Id>(points.size());

    // Core allocation
    MatrixT<double> internal(nrowtot, ncol);

    // Loading the information from points
    for (Id irow = 0; irow < nrowtot; irow++)
    {
      const VectorDouble& coords = points[irow].getCoords();
      for (Id icol = 0; icol < ncol; icol++)
      {
        internal(irow, icol) = coords[icol];
      }
    }

    *n_samples = nrowtot;
    *n_features = ncol;
    return internal;
  }

  MatrixT<double> Ball::_getInformationFromMesh(
    const AMesh* mesh,
    Id* n_samples,
    Id* n_features)
  {
    VectorDouble oneColumn;
    Id ndim = mesh->getNDim();
    Id nmesh = mesh->getNMeshes();

    // Core allocation
    MatrixT<double> internal(nmesh, ndim);

    // Loading the information from mesh
    for (Id imesh = 0; imesh < nmesh; imesh++)
    {
      mesh->getBarycenterInPlace(imesh, internal.getRow(imesh));
    }

    *n_samples = nmesh;
    *n_features = ndim;
    return internal;
  }
} // namespace gstlrn
