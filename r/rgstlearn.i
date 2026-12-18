/******************************************************************************/
/*                                                                            */
/*                             gstlearn R package                             */
/*                                                                            */
/* Copyright (c) (2023) MINES Paris / ARMINES                                 */
/* Authors: gstlearn Team                                                     */
/* Website: https://gstlearn.org                                              */
/* License: GPL v3                                                            */
/*                                                                            */
/******************************************************************************/
%module(directors="1") gstlearn // TODO : configure this using CMake configure_file

// Note : Keep order in this file!

// https://stackoverflow.com/a/26035360/3952924
#%import "doc/documentation.i"

//////////////////////////////////////////////////////////////
//   Ignore functions that are not exportable with SWIG     //
//////////////////////////////////////////////////////////////


//////////////////////////////////////////////////////////////
//       Specific typemaps and fragments for R language     //
//////////////////////////////////////////////////////////////

%begin %{
// For isnan
#include <cmath>
// For isinf
#include <math.h>
// For cout
#include <iostream>
%}

namespace gstlrn {
%fragment("ToCpp", "header")
{
  template <typename Type> int convertToCpp(SEXP obj, Type& value);

  template <> int convertToCpp(SEXP obj, Id& value)
  {
    // Check argument
    if (obj == NULL) return SWIG_TypeError;

    int myres = SWIG_TypeError;
    if (Rf_length(obj) > 0) // Prevent NULL value from becoming NA
    {
      if (TYPEOF(obj) == REALSXP)
      {
        double dval = REAL(obj)[0];
        if (!R_finite(dval))
          value = getNA<Id>();
        else
          value = static_cast<Id>(dval);
        myres = SWIG_OK;
      }
      else
      {
        myres = SWIG_AsVal_long_SS_long(obj, &value);
        if (SWIG_IsOK(myres) && value == R_NaInt) // NA, NaN, Inf or out of bounds value becomes NA
          value = getNA<Id>();
      }
    }
    return myres;
  }
  template <> int convertToCpp(SEXP obj, double& value)
  {
    // Test argument
    if (obj == NULL) return SWIG_TypeError;

    int myres = SWIG_TypeError;
    if (Rf_length(obj) > 0) // Prevent NULL value from becoming NA
    {
      myres = SWIG_AsVal_double(obj, &value);
      //std::cout << "convertToCpp(double): value=" << value << std::endl;
      if (SWIG_IsOK(myres) && !R_finite(value)) // NA, NaN, Inf or out of bounds value becomes NA
        value = getNA<double>();
    }
    return myres;
  }
  template <> int convertToCpp(SEXP obj, String& value)
  {
    // Test argument
    if (obj == NULL) return SWIG_TypeError;

    int myres = SWIG_TypeError;
    if (Rf_length(obj) > 0) // Prevent NULL value from being accepted
    {
      myres = SWIG_AsVal_std_string(obj, &value);
      //std::cout << "convertToCpp(String): value=" << value << std::endl;
      // No undefined
    }
    return myres;
  }
  template <> int convertToCpp(SEXP obj, float& value)
  {
    // Test argument
    if (obj == NULL) return SWIG_TypeError;

    int myres = SWIG_TypeError;
    if (Rf_length(obj) > 0) // Prevent NULL value from becoming NA
    {
       myres = SWIG_AsVal_float(obj, &value);
      //std::cout << "convertToCpp(float): value=" << value << std::endl;
      if (SWIG_IsOK(myres) && !R_finite(value)) // NA, NaN, Inf or out of bounds value becomes NA
        value = getNA<float>();
    }
    return myres;
  }
  template <> int convertToCpp(SEXP obj, UChar& value)
  {
    // Test argument
    if (obj == NULL) return SWIG_TypeError;

    int myres = SWIG_TypeError;
    if (Rf_length(obj) > 0) // Prevent NULL value from becoming NA
    {
      long v = 0;
      myres = SWIG_AsVal_long(obj, &v);
      //std::cout << "convertToCpp(UChar): value=" << v << std::endl;
      if (myres == SWIG_OverflowError ||
          v < std::numeric_limits<UChar>::min() ||
          v > std::numeric_limits<UChar>::max()) // Out of bound value is error (no NA for UChar)
      {
        myres = SWIG_OverflowError;
      }
      else if (!SWIG_IsOK(myres) || v == R_NaInt) // NA, NaN or Inf is error (no NA for UChar)
      {
        myres = SWIG_TypeError;
      }
      else
      {
        value = static_cast<UChar>(v);
      }
    }
    return myres;
  }
  template <> int convertToCpp(SEXP obj, bool& value)
  {
    // Test argument
    if (obj == NULL) return SWIG_TypeError;

    long v = 0;
    int myres = SWIG_AsVal_long(obj, &v);
    //std::cout << "convertToCpp(bool): value=" << v << std::endl;
    if (v == 0)
      value = false;
    else
      value = true;
    return myres;
  }

  // Certainly not the most efficient way to convert vectors,
  // but at least, I can test each value for particular NAs
  SEXP getElem(SEXP obj, int i)
  {
    if (Rf_isInteger(obj))      return Rf_ScalarInteger(INTEGER(obj)[i]);
    if (Rf_isReal(obj))         return Rf_ScalarReal(REAL(obj)[i]);
    if (Rf_isString(obj))       return Rf_ScalarString(STRING_ELT(obj, i));
    if (Rf_isLogical(obj))      return Rf_ScalarLogical(LOGICAL(obj)[i]);
    if (TYPEOF(obj) == VECSXP)  return VECTOR_ELT(obj, i);
    return SEXP();
  }

  template <typename Vector>
  int vectorToCpp(SEXP obj, Vector& vec)
  {
    // Type definitions
    using ValueType = typename Vector::value_type;
    vec.clear();

    // Test argument
    if (obj == NULL) return SWIG_TypeError;
    if (obj == R_NilValue) return SWIG_NullReferenceError;
    if (TYPEOF(obj) == EXTPTRSXP) return SWIG_TypeError;

    // Conversion
    int myres = SWIG_OK;
    int size = (int)Rf_length(obj);
    if (size > 0)
    {
      // Real vector
      vec.reserve(size);
      for (int i = 0; i < size && SWIG_IsOK(myres); i++)
      {
        SEXP item = getElem(obj,i); // item could be NULL or NIL
        if (TYPEOF(item) == NILSXP) continue; // If NIL, no error
        ValueType value;
        myres = convertToCpp(item, value);
        if (SWIG_IsOK(myres))
          vec.push_back(value);
      }
    }
    // else length = 0, empty vector
    return myres;
  }

  template <typename VectorVector>
  int vectorVectorToCpp(SEXP obj, VectorVector& vvec)
  {
    // Type definitions
    using InputVector = typename VectorVector::value_type;
    vvec.clear();

    // Test argument
    if (obj == NULL) return SWIG_TypeError;
    if (obj == R_NilValue) return SWIG_NullReferenceError;
    if (TYPEOF(obj) == EXTPTRSXP) return SWIG_TypeError;

    // Conversion
    int myres = SWIG_OK;
    int size = (int)Rf_length(obj);
    if (size == 1)
    {
      InputVector vec;
      SEXP item = getElem(obj,0);
      // Try to convert
      if (TYPEOF(item) == NILSXP)
        myres = vectorToCpp(obj, vec);
      else
        myres = vectorToCpp(item, vec);
      if (SWIG_IsOK(myres))
        vvec.push_back(vec);
    }
    else if (size > 1)
    {
      for (int i = 0; i < size && SWIG_IsOK(myres); i++)
      {
        SEXP item = getElem(obj,i);
        InputVector vec;
        myres = vectorToCpp(item, vec);
        if (SWIG_IsOK(myres))
          vvec.push_back(vec);
      }
    }
    // else length = 0, empty vector
    return myres;
  }

  int matrixDenseToCpp(SEXP obj, MatrixDense& mat)
  {
    mat.resize(0, 0);
    if (obj == NULL) return SWIG_TypeError;
    if (obj == R_NilValue) return SWIG_NullReferenceError;
    if (TYPEOF(obj) == EXTPTRSXP) return SWIG_TypeError;
    if (!Rf_isMatrix(obj)) return SWIG_TypeError;

    // Conversion
    int size = (int)Rf_length(obj);
    if (size <= 0) return SWIG_TypeError;

    int myres = SWIG_OK;
    int nrows = Rf_nrows(obj);
    int ncols = Rf_ncols(obj);
    mat.resize(nrows, ncols);
    if (!mat.empty())
    {
      int lec = 0;
      for (int icol = 0; icol < ncols; icol++)
        for (int irow = 0; irow < nrows; irow++, lec++)
        {
          SEXP item = getElem(obj,lec);
          if (TYPEOF(item) == NILSXP) continue; // If NIL, no error
          double value;
          myres = convertToCpp(item, value);
          mat.setValue(irow, icol, value);
        }
    }
    return myres;
  }

  int matrixSparseToCpp(SEXP obj, MatrixSparse& mat)
  {
    if (obj == NULL) return SWIG_TypeError;
    if (obj == R_NilValue) return SWIG_NullReferenceError;
    if (TYPEOF(obj) == REALSXP) return SWIG_TypeError;

    int size = (int)Rf_length(obj);
    if (size <= 0) return SWIG_TypeError;

    // Extract the dimensions of the Matrix
    SEXP R_dims = Rf_getAttrib(obj, Rf_install("Dim"));
    if (R_dims == R_NilValue) return SWIG_TypeError;
    int* dims = INTEGER(R_dims);
    int nrows = dims[0];
    int ncols = dims[1];

    // Assuming 'obj' is of class "CsparseMatrix" in R, extract non-zero elements
    SEXP R_i = Rf_getAttrib(obj, Rf_install("i"));
    SEXP R_j = Rf_getAttrib(obj, Rf_install("j"));
    SEXP R_p = Rf_getAttrib(obj, Rf_install("p"));
    SEXP R_x = Rf_getAttrib(obj, Rf_install("x"));

    int nnz = Rf_length(R_x);
    double* data = REAL(R_x);

    std::vector<int> Vrows(nnz);
    int* rows = nullptr;
    if (R_i != R_NilValue)
      rows = INTEGER(R_i);
    else
    {
      rows = Vrows.data();
      convertIndptrToIndices(nrows, INTEGER(R_p), rows);
    }

    std::vector<int> Vcols(nnz);
    int* cols = nullptr;
    if (R_j != R_NilValue)
      cols = INTEGER(R_j);
    else
    {
      cols = Vcols.data();
      convertIndptrToIndices(ncols, INTEGER(R_p), cols);
    }

    NF_Triplet NFT;
    for (int i = 0; i < nnz; i++)
      NFT.add(rows[i], cols[i], data[i]);
    NFT.force(nrows, ncols);
    mat.resize(nrows, ncols);
    mat.resetFromTriplet(NFT);

    return SWIG_OK;
  }

}

// Add typecheck typemaps for dispatching functions
%typemap(rtypecheck, noblock=1) const Id&, Id                                                 { length($arg) == 1 && (is.integer(unlist($arg)) || is.numeric(unlist($arg))) }
%typemap(rtypecheck, noblock=1) const double&, double                                         { length($arg) == 1 &&  is.numeric(unlist($arg)) }
%typemap(rtypecheck, noblock=1) const String&, String                                         { length($arg) == 1 &&  is.character(unlist($arg)) }
%typemap(rtypecheck, noblock=1) const std::string_view, std::string_view                      { length($arg) == 1 &&  is.character(unlist($arg)) }
%typemap(rtypecheck, noblock=1) const float&, float                                           { length($arg) == 1 &&  is.numeric(unlist($arg)) }
%typemap(rtypecheck, noblock=1) const UChar&, UChar                                           { length($arg) == 1 && (is.integer(unlist($arg)) || is.numeric(unlist($arg))) }
%typemap(rtypecheck, noblock=1) const bool&, bool                                             { length($arg) == 1 &&  is.logical(unlist($arg)) }
%typemap(rtypecheck, noblock=1) const gstlrn::VectorInt&, gstlrn::VectorInt                   { length($arg) == 0 || (length($arg) > 0 && (is.integer(unlist($arg)) || is.numeric(unlist($arg)))) }
%typemap(rtypecheck, noblock=1) const gstlrn::VectorDouble&, gstlrn::VectorDouble             { length($arg) == 0 || (length($arg) > 0 &&  is.numeric(unlist($arg))) }
%typemap(rtypecheck, noblock=1) const gstlrn::VectorString&, gstlrn::VectorString             { length($arg) == 0 || (length($arg) > 0 &&  is.character(unlist($arg))) }
%typemap(rtypecheck, noblock=1) const gstlrn::VectorFloat&, gstlrn::VectorFloat               { length($arg) == 0 || (length($arg) > 0 &&  is.numeric(unlist($arg))) }
%typemap(rtypecheck, noblock=1) const gstlrn::VectorUChar&, gstlrn::VectorUChar               { length($arg) == 0 || (length($arg) > 0 && (is.integer(unlist($arg)) || is.numeric(unlist($arg)))) }
%typemap(rtypecheck, noblock=1) const gstlrn::VectorBool&, gstlrn::VectorBool                 { length($arg) == 0 || (length($arg) > 0 &&  is.logical(unlist($arg))) }
%typemap(rtypecheck, noblock=1) const gstlrn::VectorVectorInt&, gstlrn::VectorVectorInt       { length($arg) == 0 || (length($arg) > 0 &&
                                                                               (length($arg[[1]]) == 0 || (length($arg[[1]]) > 0 && (is.integer(unlist($arg[[1]])) || is.numeric(unlist($arg[[1]])))))) }
%typemap(rtypecheck, noblock=1) const gstlrn::VectorVectorDouble&, gstlrn::VectorVectorDouble { length($arg) == 0 || (length($arg) > 0 &&
                                                                               (length($arg[[1]]) == 0 || (length($arg[[1]]) > 0 && is.numeric(unlist($arg[[1]]))))) }

%fragment("FromCpp", "header")
{
  template <typename InputType> struct OutTraits;
  template <> struct OutTraits<Id>      { using OutputType = Id; };
  template <> struct OutTraits<double>  { using OutputType = double; };
  template <> struct OutTraits<String>  { using OutputType = String; };
  template <> struct OutTraits<float>   { using OutputType = float; };
  template <> struct OutTraits<UChar>   { using OutputType = UChar; };
  template <> struct OutTraits<bool>    { using OutputType = bool; };

  template <typename Type> typename OutTraits<Type>::OutputType convertFromCpp(const Type& value);
  template <> Id convertFromCpp(const Id& value)
  {
    //std::cout << "convertFromCpp(Id): value=" << value << std::endl;
    if (isNA<Id>(value))
      return R_NaInt;
    return value;
  }
  template <> double convertFromCpp(const double& value)
  {
    //std::cout << "convertFromCpp(double): value=" << value << std::endl;
    if (isNA<double>(value))
      return R_NaReal;
    return value;
  }
  template <> String convertFromCpp(const String& value)
  {
    //std::cout << "convertFromCpp(String): value=" << value << std::endl;
    return value; // No special conversion provided
  }
  template <> float convertFromCpp(const float& value)
  {
    //std::cout << "convertFromCpp(float): value=" << value << std::endl;
    if (isNA<float>(value))
      return R_NaReal;
    return value;
  }
  template <> UChar convertFromCpp(const UChar& value)
  {
    //std::cout << "convertFromCpp(UChar): value=" << value << std::endl;
    return value; // No special conversion provided
  }
  template <> bool convertFromCpp(const bool& value)
  {
    //std::cout << "convertFromCpp(bool): value=" << value << std::endl;
    return value; // No special conversion provided
  }

  template <typename Type> SEXP objectFromCpp(const Type& value);
  template <> SEXP objectFromCpp(const Id& value)
  {
    return Rf_ScalarInteger(static_cast<int>(convertFromCpp(value)));
  }
  template <> SEXP objectFromCpp(const double& value)
  {
    return Rf_ScalarReal(convertFromCpp(value));
  }
  template <> SEXP objectFromCpp(const String& value)
  {
    return Rf_ScalarString(Rf_mkChar(convertFromCpp(value).c_str()));
  }
  template <> SEXP objectFromCpp(const float& value)
  {
    return Rf_ScalarReal(static_cast<double>(convertFromCpp(value)));
  }
  template <> SEXP objectFromCpp(const UChar& value)
  {
    return Rf_ScalarInteger(static_cast<int>(convertFromCpp(value)));
  }
  template <> SEXP objectFromCpp(const bool& value)
  {
    return Rf_ScalarLogical(static_cast<int>(convertFromCpp(value)));
  }

  template <typename Vector>
  int vectorFromCpp(SEXP* obj, const Vector& vec)
  {
    // Type definitions
    int myres = SWIG_TypeError;
    using SizeType = typename Vector::size_type;

    // Test NA values
    auto vec2 = vec.getVector();
    SizeType size = vec2.size();
    for(SizeType i = 0; i < size; i++)
    {
      vec2[i] = convertFromCpp(vec2[i]);
    }
    // Convert to R vector
    *obj = swig::from(vec2);
    myres = (*obj) == NULL ? SWIG_TypeError : SWIG_OK;
    return myres;
  }

  template <typename VectorVector>
  int vectorVectorFromCpp(SEXP* obj, const VectorVector& vec)
  {
    // Type definitions
    int myres = SWIG_TypeError;
    using SizeType = typename VectorVector::size_type;

    // https://cpp.hotexamples.com/examples/-/-/Rf_allocVector/cpp-rf_allocvector-function-examples.html
    SizeType size = vec.size();
    PROTECT(*obj = Rf_allocVector(VECSXP, size));
    if(*obj != NULL)
    {
      myres = SWIG_OK;
      for(SizeType i = 0; i < size && SWIG_IsOK(myres); i++)
      {
        SEXP rvec;
        myres = vectorFromCpp(&rvec, vec.at(i));
        if (SWIG_IsOK(myres))
          SET_VECTOR_ELT(*obj, i, rvec);
      }
    }
    UNPROTECT(1);
    return myres;
  }

  int matrixDenseFromCpp(SEXP* obj, const MatrixDense& mat)
  {
    // Local definitions
    auto nrows = static_cast<int>(mat.getNRows());
    auto ncols = static_cast<int>(mat.getNCols());

    // Create a Matrix
    PROTECT(*obj = Rf_allocMatrix(REALSXP, nrows, ncols));
    if (*obj != NULL)
    {
      double* r_data = REAL(*obj);
      VectorDouble values = mat.getValues();
      std::copy(values.begin(), values.end(), r_data);
    }
    UNPROTECT(1);
    return SWIG_OK;
  }

  int matrixDenseFromCppCreate(SEXP* obj, const MatrixDense& mat)
  {
    *obj = SWIG_R_NewPointerObj(SWIG_as_voidptr(&mat), SWIGTYPE_p_gstlrn__MatrixDense, 0 |  0 );
    int myres = (*obj) == NULL ? SWIG_TypeError : SWIG_OK;
    return myres;
  }

  int matrixSparseFromCpp(SEXP* obj, const MatrixSparse& mat)
  {
    // Type definitions
    auto nrows = mat.getNRows();
    auto ncols = mat.getNCols();
    auto nnz   = mat.getNonZeros();

    // Transform the input Matrix into a Triplet
    NF_Triplet NFT = mat.getMatrixToTriplet();

    // Create numpy arrays for indices, indptr, and data
    SEXP R_i   = PROTECT(Rf_allocVector(INTSXP, nnz));      // row indices
    SEXP R_j   = PROTECT(Rf_allocVector(INTSXP, nnz));      // column indices
    SEXP R_x   = PROTECT(Rf_allocVector(REALSXP, nnz));     // non-zero values
    SEXP R_dim = PROTECT(Rf_allocVector(INTSXP, 2));        // dimensions

    int* dims = INTEGER(R_dim);    // Pointer to 'R_dim'
    int* rows = INTEGER(R_i);      // Pointer to 'R_i'
    int* cols = INTEGER(R_j);      // Pointer to 'R_j'
    double* data = REAL(R_x);      // Pointer to 'R_x'

    dims[0] = static_cast<int>(nrows);
    dims[1] = static_cast<int>(ncols);
    for (int i = 0; i < nnz; ++i)
    {
      rows[i] = static_cast<int>(NFT.getRow(i));
      cols[i] = static_cast<int>(NFT.getCol(i));
      data[i] = NFT.getValue(i);
    }

    // Create a dgTMatrix object in R
    SEXP classDef = PROTECT(R_getClassDef("dgTMatrix"));
    if (classDef == R_NilValue) {
        UNPROTECT(5);
        Rf_error("Could not find class definition for 'dgTMatrix'. Make sure the 'Matrix' package is loaded.");
    }

    PROTECT(*obj = NEW_OBJECT(classDef));
    SET_SLOT(*obj, Rf_install("i"), R_i);
    SET_SLOT(*obj, Rf_install("j"), R_j);
    SET_SLOT(*obj, Rf_install("x"), R_x);
    SET_SLOT(*obj, Rf_install("Dim"), R_dim);

    UNPROTECT(6); // Unprotect R objects (R_i, R_j, R_x, R_dim, and classDef)
    return SWIG_OK;
  }

  int matrixSparseFromCppCreate(SEXP* obj, const MatrixSparse& mat)
  {
    *obj = SWIG_R_NewPointerObj(SWIG_as_voidptr(&mat), SWIGTYPE_p_gstlrn__MatrixSparse, 0 |  0 );
    int myres = (*obj) == NULL ? SWIG_TypeError : SWIG_OK;
    return myres;
  }

}

// This for automatically convert R lists to externalptr
%typemap(scoerceout) VectorInt,    VectorInt*,    VectorInt&,
                     VectorDouble, VectorDouble*, VectorDouble&,
                     VectorString, VectorString*, VectorString&,
                     VectorFloat,  VectorFloat*,  VectorFloat&,
                     VectorUChar,  VectorUChar*,  VectorUChar&,
                     VectorBool,   VectorBool*,   VectorBool&
 %{    %}

%typemap(scoerceout) VectorVectorInt,    VectorVectorInt*,    VectorVectorInt&,
                     VectorVectorDouble, VectorVectorDouble*, VectorVectorDouble&,
                     VectorVectorFloat,  VectorVectorFloat*,  VectorVectorFloat&
 %{    %}

%typemap(scoerceout) std::string_view, const std::string_view
%{    %}

//%typemap(scoerceout) MatrixDense,     MatrixDense*,     MatrixDense&,
//                     MatrixSquare,   MatrixSquare*,   MatrixSquare&,
//                     MatrixSymmetric, MatrixSymmetric*, MatrixSymmetric&,
//                     MatrixSparse,          MatrixSparse*,          MatrixSparse&
// %{    %}

// Automatic Conversion for NamingConvention
%typemap(scoercein) NamingConvention, NamingConvention &, const NamingConvention, const NamingConvention &
%{
  if (typeof($input) == "character") $input = NamingConvention($input);
  if (inherits($input, "ExternalReference")) $input = slot($input, "ref");
%}
}

%include "typemaps_optional_r.i"
%include "typemaps_roleID_r.i"
%include "typemaps_colID_r.i"
%include "typemaps_multID_r.i"

//////////////////////////////////////////////////////////////
//         C++ library SWIG includes and typemaps           //
//////////////////////////////////////////////////////////////

%include ../swig/swig_inc.i

//////////////////////////////////////////////////////////////
//                C++ library SWIG interface                //
//////////////////////////////////////////////////////////////

%include ../swig/swig_exp.i

//////////////////////////////////////////////////////////////
//                    Add C++ extension                     //
//////////////////////////////////////////////////////////////

%include ../swig/generated_r.i
%{
  #include <stdio.h>
  #include <string>

  #include <R_ext/Print.h>
  #include <R_ext/Error.h>
  #include <R.h>
  #include <Rinternals.h>

  // https://stackoverflow.com/a/70586898
  void replace_all(std::string& s,
                   const std::string& toReplace,
                   const std::string& replaceWith)
  {
    std::string buf;
    std::size_t pos = 0;
    std::size_t prevPos;

    // Reserves rough estimate of final size of string.
    buf.reserve(s.size());

    while (true)
    {
      prevPos = pos;
      pos = s.find(toReplace, pos);
      if (pos == std::string::npos)
        break;
      buf.append(s, prevPos, pos - prevPos);
      buf += replaceWith;
      pos += toReplace.size();
    }

    buf.append(s, prevPos, s.size() - prevPos);
    s.swap(buf);
  }

  void R_Write(const char *string)
  {
    if (string == NULL) return;
    auto length = strlen(string);
    if (length > 0)
    {
      Rprintf("%s", string);
    }
  }

  void R_Warning(const char *string)
  {
    R_Write(string);
  }

  #ifndef _WIN32
  #define R_INTERFACE_PTRS 1
  #include <Rinterface.h>
  void R_Read(const char *prompt,char *answer)
  {
  #define LNG 100
    char reponse[LNG];
    (void) strcpy(reponse,"");
    (void) strcpy(answer ,"");
    ptr_R_ReadConsole(prompt,(unsigned char*) reponse,LNG,0);
    auto longueur = strlen(reponse);
    reponse[longueur-1] = '\0';
    if (strlen(reponse) > 0) (void) strcpy(answer,reponse);
  }
  #endif // Not _WIN32

  void R_Exit(void)
  {
    Rf_error("Abort caught by C++ and return to R");
  }
%}

%init %{
  redefine_message(R_Write);
  redefine_exit(R_Exit);
%}

//////////////////////////////////////////////////////////////
//       Add target language additional features below      //
//////////////////////////////////////////////////////////////

%insert(s)
%{

##
## Add automatic display for all AStringable objects and vectors
## ------------------------------------------------------------- ##

setMethod(f = "show", signature = "_p_gstlrn__AStringable",                     definition = function(object){ AStringable_display(object) })

setMethod(f = "show", signature = "_p_gstlrn__VectorTT_double_t",               definition = function(object){ VectorTDouble_display(object) })
setMethod(f = "show", signature = "_p_gstlrn__VectorNumTT_double_t",            definition = function(object){ VectorTDouble_display(object) })

setMethod(f = "show", signature = "_p_gstlrn__VectorTT_long_long_t",            definition = function(object){ VectorTInt_display(object) })
setMethod(f = "show", signature = "_p_gstlrn__VectorNumTT_long_long_t",         definition = function(object){ VectorTInt_display(object) })

setMethod(f = "show", signature = "_p_gstlrn__VectorTT_float_t",                definition = function(object){ VectorTFloat_display(object) })
setMethod(f = "show", signature = "_p_gstlrn__VectorNumTT_float_t",             definition = function(object){ VectorTFloat_display(object) })

setMethod(f = "show", signature = "_p_gstlrn__VectorTT_String_t",               definition = function(object){ VectorString_display(object) })

setMethod(f = "show", signature = "_p_gstlrn__VectorNumTT_VectorNumTT_long_long_t_t", definition = function(object){ VectorVectorInt_display(object) })

setMethod(f = "show", signature = "_p_gstlrn__VectorNumTT_VectorNumTT_double_t_t", definition = function(object){ VectorVectorDouble_display(object) })

setMethod(f = "show", signature = "_p_gstlrn__VectorNumTT_VectorNumTT_float_t_t",  definition = function(object){ VectorVectorFloat_display(object) })

setMethod(f = "as.character", signature = "_p_gstlrn__VectorCategory",             definition = function(x, ...) { x$toString() })

##
## Add function for fixing inheritance issue (known caveat):
## https://github.com/gstlearn/gstlearn/issues/308
## ---------------------------------------------------- ##

"getMethodsOfClass" <- function(name)
{
  x=ls(envir=asNamespace("gstlearn"))
  split_vec = strsplit(x,"_")
  first_part <- sapply(split_vec, function(x) x[1])
  second_part <- sapply(split_vec, function(x) x[2])
  len = sapply(split_vec,function(x) length(x))
  ind = (first_part == name) & len == 2
  return(second_part[ind])
}

"addMethodToList" <- function(classe,namemethod,listcur)
{
  listcur[[namemethod]] <- get(paste0(classe, "_", namemethod))
  return(listcur)
}

"generateListMethods" <-function(listclasses)
{
  accessorFuns = list()
  for (classe in listclasses)
  {
    methodsName = getMethodsOfClass(classe)
    for (namemethod in methodsName)
    {
      accessorFuns = addMethodToList(classe,namemethod,accessorFuns)
    }
  }
  return(accessorFuns)
}

"addMethodsFromNames" <- function(derived,listmethods) {
  setMethod(
    "$", paste0("_p_gstlrn__", derived),
    function(x, name) {
      idx = match(name, names(listmethods))
      if (is.na(idx)) {
        return(callNextMethod(x, name))
      }
      f = listmethods[[idx]]
      result = function(...) {
        f(x, ...)
      }
      return(result)
    }
  )
}

# Add methods to derived class (list classes must be ordered from
# the most abstract to the most concrete)
"addMethods" <- function(derived,listclasses) {
  listfull = c(listclasses,derived)
  addMethodsFromNames(derived, generateListMethods(listfull))
}

##
## Add operator [] to VectorXXX R class [1-based index]
## ---------------------------------------------------- ##

"getVitem" <-
function(x, i)
{
  idx = as.integer(i)
  if (length(idx) > 1) {
    sapply(idx, function(n) {
      if (n < 1 || n > x$length())
        stop("Index out of range")
      x$getAt(n-1)
    })
  }
  else {
    x$getAt(idx-1)
  }
}

"setVitem" <-
function(x, i, value)
{
  idx = as.integer(i)
  if (length(idx) > 1) {
    sapply(1:length(i), function(n) {
      if (i[n] < 1 || i[n] > x$length())
        stop("Index out of range")
      x$setAt(i[n]-1, value[n])
    })
  }
  else {
    x$setAt(idx-1, value)
  }
  x
}

setMethod('[',    '_p_gstlrn__VectorTT_long_long_t',                          getVitem)
setMethod('[<-',  '_p_gstlrn__VectorTT_long_long_t',                          setVitem)
setMethod('[',    '_p_gstlrn__VectorTT_double_t',                             getVitem)
setMethod('[<-',  '_p_gstlrn__VectorTT_double_t',                             setVitem)
setMethod('[',    '_p_gstlrn__VectorTT_String_t',                             getVitem) # TODO : Different from swigex and don't know why (_p_VectorTT_std__string_t)
setMethod('[<-',  '_p_gstlrn__VectorTT_String_t',                             setVitem) # TODO : Different from swigex and don't know why (_p_VectorTT_std__string_t)
setMethod('[',    '_p_gstlrn__VectorTT_float_t',                              getVitem)
setMethod('[<-',  '_p_gstlrn__VectorTT_float_t',                              setVitem)
setMethod('[',    '_p_gstlrn__VectorTT_UChar_t',                              getVitem)
setMethod('[<-',  '_p_gstlrn__VectorTT_UChar_t',                              setVitem)
setMethod('[',    '_p_gstlrn__VectorNumTT_long_long_t',                       getVitem)
setMethod('[<-',  '_p_gstlrn__VectorNumTT_long_long_t',                       setVitem)
setMethod('[',    '_p_gstlrn__VectorNumTT_double_t',                          getVitem)
setMethod('[<-',  '_p_gstlrn__VectorNumTT_double_t',                          setVitem)
setMethod('[',    '_p_gstlrn__VectorNumTT_float_t',                           getVitem)
setMethod('[<-',  '_p_gstlrn__VectorNumTT_float_t',                           setVitem)
setMethod('[',    '_p_gstlrn__VectorNumTT_UChar_t',                           getVitem)
setMethod('[<-',  '_p_gstlrn__VectorNumTT_UChar_t',                           setVitem)
setMethod('[[',   '_p_gstlrn__VectorNumTT_VectorNumTT_long_long_t_t',         getVitem)
setMethod('[[<-', '_p_gstlrn__VectorNumTT_VectorNumTT_long_long_t_t',         setVitem)
setMethod('[[',   '_p_gstlrn__VectorNumTT_VectorNumTT_double_t_t',            getVitem)
setMethod('[[<-', '_p_gstlrn__VectorNumTT_VectorNumTT_double_t_t',            setVitem)
setMethod('[[',   '_p_gstlrn__VectorNumTT_VectorNumTT_float_t_t',             getVitem)
setMethod('[[<-', '_p_gstlrn__VectorNumTT_VectorNumTT_float_t_t',             setVitem)

##
## Add toTL for Vector* R classes
## ----------------------------- ##

"Vector_toTL" <- function(x)
{
  unlist(lapply(seq(1,x$size()), getVitem, x=x))
}

"VectorTDouble_toTL" <- function(x) { Vector_toTL(x) }
"VectorTInt_toTL"    <- function(x) { Vector_toTL(x) }
"VectorTFloat_toTL"  <- function(x) { Vector_toTL(x) }
"VectorTUChar_toTL"  <- function(x) { Vector_toTL(x) }
"VectorTString_toTL" <- function(x) { Vector_toTL(x) }

##
## Add operator [] to Db R class
## ----------------------------- ##

"is.undef" <- function(x)
{
  if (length(x) <= 0) return(TRUE)
  if (length(x) > 1) return(FALSE)
  if (is.na(x)) return(TRUE)
  return(FALSE)
}

"DbIdentifyRows" <- function(db, i)
{
  if (is.numeric(i)) {
      # Translate info 0-based number if numeric
      rows <- i - 1
    } else {
      messerr("The Row index should be numeric")
      stop()
    }
    rows = db$shrinkToValidRows(rows)
  rows
}

"DbIdentifyCols" <- function(db, j)
{
  namcol <- NA

  # Decode the Column number(s)
  if (is.numeric(j)) {
    # Translate into 0-based numbers if numeric and handle vectors
    indices <- as.integer(j - 1)
    namcol <- sapply(indices, function(idx) db$getName(idx))
  } else {
    namcol <- db$identifyNames(j)
  }
  namcol
}

"DbCheckNrows" <-
function (db, nrows, use_sel = FALSE)
{
  # Check whether nrows is a multiple of active samples (when use_sel is TRUE)
  # or total samples (when use_sel is FALSE)
  use_sel = isTRUE(use_sel)
  n_ref = as.integer(db$getNSample(use_sel))

  if (nrows <= 0) {
    messerr("Input table must have at least one row.")
    stop()
  }

  if (n_ref > 0) {
    if ((nrows %% n_ref) == 0) {
      return(list(use_sel = use_sel, multiplicity = as.integer(nrows %/% n_ref)))
    }
    messerr(paste0(
      "Dimension error: number of rows (",
      nrows,
      ") must be a multiple of ",
      if (use_sel) "active" else "total",
      " samples (",
      n_ref,
      ")."
    ))
    stop()
  }

  list(use_sel = use_sel, multiplicity = 1)
}

"getDbitem" <-
function (x, i, j, ..., drop = TRUE)
{
  db   <- x
  args = list()
  if (deparse(substitute(i)) != "") args = append(args, list(i))
  if (deparse(substitute(j)) != "") args = append(args, list(j))
  dots = list(...)
  if (length(dots) > 0) args = append(args, dots)
  nargs = length(args)
  nech_abs = db$getNSample()
  ncol_abs = db$getNColumn()
  rows <- NA
  namcols <- NA

  if (nargs == 2) {
    rows = DbIdentifyRows(db, unlist(args[1]))
    namcols = DbIdentifyCols(db, unlist(args[2]))
  } else if (nargs == 1) {
    namcols = DbIdentifyCols(db, unlist(args[1]))
  }

  isRowUndefined = is.undef(rows)
  if (isRowUndefined) rows = seq(0, nech_abs - 1)

  isColUndefined = is.undef(namcols)
  if (isColUndefined) namcols = db$getAllNames()

  row_names = rows
  nrow = length(rows)

  if (length(namcols) <= 0)
  {
    messerr("The variable does not exist")
    messerr("This is not authorized in this function")
    stop()
  }
  else if (length(namcols) == 1 && max(1, as.integer(db$getNVersions(namcols[1]))) > 1 && exists("ColID"))
  {
    nm = namcols[1]
    nvers = as.integer(db$getNVersions(nm))
    cols_list = lapply(seq_len(nvers), function(iv) {
      col_vals = db$getColumn(ColID(nm, iv - 1))
      col_vals[rows + 1]
    })
    res = as.data.frame(cols_list, optional = TRUE)
    names(res) = paste0(nm, ".", seq_len(nvers) - 1)
    row.names(res) = row_names
  }
  else
  {
    res <- db$getValues(namcols, rows)

    if (length(res) > 0 && nrow > 0 && (length(res) %% nrow) == 0) {
      actual_ncol = as.integer(length(res) / nrow)
      if (nrow > 1 && actual_ncol > 1) {
        res <- as.data.frame(matrix(res, nrow = nrow, ncol = actual_ncol, byrow = FALSE))
        if (length(namcols) == actual_ncol) {
          names(res) = namcols
        } else {
          col_labels = unlist(lapply(namcols, function(nm) {
            nv = max(1, as.integer(db$getNVersions(nm)))
            if (nv > 1) paste0(nm, ".", seq_len(nv) - 1) else nm
          }))
          if (length(col_labels) == actual_ncol) {
            names(res) = col_labels
          }
        }
        row.names(res) = row_names
      }
    }
  }
  res
}

"setDbitem" <-
function (db, name, value, irow = NA, icol = NA, flag_compress = TRUE, use_sel = FALSE)
{
  use_sel = isTRUE(use_sel)
  flag_compress = isTRUE(flag_compress)

  if (is.null(value)) {
    messerr("Input value cannot be NULL.")
    stop()
  }

  if (is.matrix(value) || is.data.frame(value)) {
    tab = as.matrix(value)
    nrows = as.integer(nrow(tab))
    ncols = as.integer(ncol(tab))
    vals = suppressWarnings(as.numeric(tab))
  } else {
    vals = suppressWarnings(as.numeric(value))
    nrows = as.integer(length(vals))
    ncols = 1L
  }

  role_undef = ERole_fromKey("UNDEFINED")

  targets = character(0)
  if (!is.null(name) && length(name) > 0L) {
    exp_res = tryCatch(db$expandNameList(name), error = function(e) character(0))
    if (length(exp_res) > 0L) {
      targets = as.character(exp_res)
    } else {
      id_res = tryCatch(db$identifyNames(name), error = function(e) character(0))
      targets = if (length(id_res) > 0L) as.character(id_res) else as.character(name)
    }
  }

  if (!is.na(irow[1])) {
    rows_idx = as.integer(irow)
    n_tot = as.integer(Db_getNSample(db, FALSE))
    if (any(is.na(rows_idx)) || any(rows_idx < 1L) || any(rows_idx > n_tot)) {
      messerr("Row index out of range.")
      stop()
    }
    n_target = length(rows_idx)
    if (length(vals) == 1L && n_target > 1L) {
      vals = rep(vals[1], n_target)
    } else if (length(vals) != n_target * ncols) {
      messerr("Dimension error: value length does not match selected rows.")
      stop()
    }

    col_names = if (is.na(icol[1])) targets else targets[as.integer(icol)]
    if (length(col_names) != ncols) {
      messerr("Dimension error: number of columns does not match target columns.")
      stop()
    }

    for (j in seq_len(ncols)) {
      cname = col_names[j]
      if (!isTRUE(Db_hasColumn(db, cname))) {
        Db_addOneColumn(db, cname, 0.0, rep(NA_real_, n_tot), role_undef, 0L, 1L, FALSE)
      }
      cur_col = Db_getColumn(db, cname, FALSE)
      start_idx = (j - 1L) * n_target + 1L
      end_idx = j * n_target
      cur_col[rows_idx] = vals[start_idx:end_idx]
      Db_setColumn(db, cname, cur_col, FALSE)
    }

    return(invisible(db))
  }

  n_ref = as.integer(Db_getNSample(db, use_sel))

  if (length(vals) == 1L && ncols == 1L && n_ref > 1L) {
    vals = rep(vals[1], n_ref)
    nrows = n_ref
  }

  chk = DbCheckNrows(db, nrows, use_sel = use_sel)
  use_sel = chk$use_sel
  multiplicity = chk$multiplicity

  if (multiplicity > 1L && ncols > 1L) {
    messerr("Simultaneous multi-version and multi-column assignment is not supported.")
    stop()
  }

  if (ncols > 1L) {
    has_existing = length(targets) == ncols &&
      all(vapply(targets, function(cn) isTRUE(Db_hasColumn(db, cn)), logical(1)))
    if (has_existing) {
      for (j in seq_len(ncols)) {
        start_idx = (j - 1L) * nrows + 1L
        end_idx = j * nrows
        c_vals = vals[start_idx:end_idx]
        if (multiplicity > 1L) {
          c_vals = c_vals[seq_len(n_ref)]
        }
        Db_setColumn(db, targets[j], c_vals, use_sel)
      }
      return(invisible(db))
    }

    if (length(targets) == 1L && isTRUE(Db_hasColumn(db, targets[1])) && nrows == n_ref) {
      nver = tryCatch(as.integer(db$getNVersions(targets[1])), error = function(e) 1L)
      if (nver == ncols) {
        Db_deleteColumn(db, targets[1])
        Db_addOneColumn(db, targets[1], 0.0, vals, role_undef, 0L, as.integer(ncols), use_sel)
        return(invisible(db))
      }
      Db_setColumn(db, targets[1], vals[seq_len(n_ref)], use_sel)
      return(invisible(db))
    }

    if (nrows == n_ref && multiplicity == 1L) {
      if (isTRUE(Db_hasColumn(db, name))) {
        Db_setColumn(db, name, vals, use_sel)
      } else {
        Db_addOneColumn(db, name, 0.0, vals, role_undef, 0L, as.integer(ncols), use_sel)
      }
      return(invisible(db))
    }

    for (j in seq_len(ncols)) {
      cname = paste0(name, ".", j - 1L)
      start_idx = (j - 1L) * nrows + 1L
      end_idx = j * nrows
      c_vals = vals[start_idx:end_idx]
      if (isTRUE(Db_hasColumn(db, cname))) {
        Db_setColumn(db, cname, c_vals, use_sel)
      } else {
        Db_addOneColumn(db, cname, 0.0, c_vals, role_undef, 0L, 1L, use_sel)
      }
    }
    return(invisible(db))
  }

  if (multiplicity > 1L) {
    target_name = if (length(targets) == 1L) targets[1] else name
    if (isTRUE(Db_hasColumn(db, target_name))) {
      Db_setColumn(db, target_name, vals, use_sel)
    } else {
      Db_addOneColumn(db, target_name, 0.0, vals, role_undef, 0L, as.integer(multiplicity), use_sel)
    }
    return(invisible(db))
  }

  target_name = if (length(targets) == 1L) targets[1] else name
  if (isTRUE(Db_hasColumn(db, target_name))) {
    Db_setColumn(db, target_name, vals, use_sel)
  } else {
    Db_addOneColumn(db, target_name, 0.0, vals, role_undef, 0L, 1L, use_sel)
  }

  invisible(db)
}

"setDbitemMethod" <-
function(x, i, j, ..., value)
{
  if (!missing(i) && !missing(j)) {
    setDbitem(x, name = j, value = value, irow = i, ...)
  } else if (!missing(i)) {
    setDbitem(x, name = i, value = value, ...)
  } else {
    messerr("Missing column/variable selector in assignment.")
    stop()
  }
}

setMethod('[',    '_p_gstlrn__Db',               getDbitem)
setMethod('[<-',  '_p_gstlrn__Db',               setDbitemMethod)
setMethod('[',    '_p_gstlrn__DbGrid',           getDbitem)
setMethod('[<-',  '_p_gstlrn__DbGrid',           setDbitemMethod)

##
## Add toTL to Db R class
## ----------------------------- ##

"Db_toTL" <- function(x)
{
  names = x$getAllNames()
  nc = x$getNColumn()
  vals = NULL
  for (i in seq(0,nc-1)) {
    vals = cbind(vals,x$getColumns(i))
  }
  df = data.frame(vals)
  names(df) = names
  df
}

##
## Add toTL to Matrix* R classes
## ----------------------------- ##

"matrix_toTL" <- function(x)
{
  Q = NULL
  if (AMatrix_isSparse(x))
  {
    if (isNamespaceLoaded("Matrix"))
    {
      NF_T = MatrixSparse_getMatrixToTriplet(x)
      Q = Triplet_toTL(NF_T)
    }
    else
      cat("This requires the library 'Matrix' to be installed\n")
  } else {
    Q = matrix(x$getValues(), nrow=x$getNRows(), ncol=x$getNCols())
  }
  Q
}

"MatrixDense_toTL" <- function(x) { matrix_toTL(x) }
"MatrixSquare_toTL" <- function(x) { matrix_toTL(x) }
"MatrixSymmetric_toTL" <- function(x) { matrix_toTL(x) }
"MatrixSparse_toTL" <- function(x) { matrix_toTL(x) }
"ProjMatrix_toTL" <- function(x) { matrix_toTL(x) }

##
## Add operator [] to Table R class
## -------------------------------- ##

"getTableitem" <-
function (x,i,j,...,drop=TRUE)
{
  table  <- x
  args = list()
  if (deparse(substitute(i)) != "") args = append(args, list(i))
  if (deparse(substitute(j)) != "") args = append(args, list(j))
  dots = list(...)
  if (length(dots) > 0) args = append(args, dots)
  nargs = length(args)
  if (nargs != 2) stop("2 arguments are mandatory")

  res = table$getValue(unlist(args[1]),unlist(args[2]))
  res
}

"setTableitem" <-
  function (x,i,j,...,value)
{
  table   <- x
  args = list()
  if (deparse(substitute(i)) != "") args = append(args, list(i))
  if (deparse(substitute(j)) != "") args = append(args, list(j))
  dots = list(...)
  if (length(dots) > 0) args = append(args, dots)
  nargs = length(args)
  if (nargs != 2) stop("2 arguments are mandatory")

  table$setValue(unlist(args[1]),unlist(args[2]),as.numeric(unlist(value)))
  table
}

setMethod('[',    '_p_gstlrn__Table',               getTableitem)
setMethod('[<-',  '_p_gstlrn__Table',               setTableitem)

##
## Add toTL to Table R class
## ----------------------------- ##

"Table_toTL" <- function(tab)
{
  nrow = tab$getNRows()
  ncol = tab$getNCols()
  mat <- matrix(tab$getValues(), byrow = FALSE, nrow=nrow, ncol=ncol)
  df = data.frame(mat)
  if (nrow > 0 && ncol > 0)
  {
 	  names(df) = tab$getColumnNames()
  	  if (length(tab$getColumnNames()) > 0)
  		  colnames(df) <- tab$getColumnNames()
 	  else
  		colnames(df) = seq(1, ncol)
  	if (length(tab$getRowNames()) > 0)
  		rownames(df) <- tab$getRowNames()
  	else
  		rownames(df) = seq(1, nrow)
  }
  df
}

##
## Add toLatex to Matrix R class
## ----------------------------- ##

matrix_general_toLatex <- function(self, col_titles = NULL, row_titles = NULL, precision = 3) {
  # Retreiving values from the object
  values <- self$getValues()
  N <- self$getNRows()
  P <- self$getNCols()

  # Reshape as a N x P matrix
  matrix_vals <- matrix(values, nrow = N, ncol = P, byrow = FALSE)

# Determine the columns alignment
  num_cols <- P + ifelse(!is.null(row_titles), 1, 0)
  col_format <- paste(rep("c", num_cols), collapse = "")

  lines <- c()

  # Header line
  if (!is.null(col_titles)) {
    if (!is.null(row_titles)) {
      header <- c("", col_titles)
    } else {
      header <- col_titles
    }
    lines <- c(lines, paste(header, collapse = " & "))
  }

  # Array lines
  for (i in seq_len(N)) {
    formatted_row <- formatC(matrix_vals[i, ], format = "f", digits = precision)

    if (!is.null(row_titles)) {
      line <- c(row_titles[i], formatted_row)
    } else {
      line <- formatted_row
    }

    lines <- c(lines, paste(line, collapse = " & "))
  }

  # Clean concatenation for Latex (without \n)
  latex_body <- paste(lines, collapse = " \\\\")  # simply "\\" for LaTeX

  latex_code <- paste0(
    "$$",
    "\\left[\\begin{array}{", col_format, "}",
    latex_body,
    "\\end{array}\\right]",
    "$$"
  )
  return(latex_code)
}

"matrix_toLatex" <- function(x, precision = 3) {
  matrix_general_toLatex(x, NULL, NULL, precision)
}

"table_toLatex" <- function(x, precision = 3) {
  colnames <- x$getColumnNames()
  rownames <- x$getRowNames()
  matrix_general_toLatex(x, colnames, rownames, precision)
}

"MatrixSparse_toLatex" <- function(x) { matrix_toLatex(x) }
"MatrixDense_toLatex" <- function(x) { matrix_toLatex(x) }
"MatrixSquare_toLatex" <- function(x) { matrix_toLatex(x) }
"MatrixSymmetric_toLatex" <- function(x) { matrix_toLatex(x) }
"Table_toLatex" <- function(x) { table_toLatex(x) }

"ProjMatrix_toLatex" <- function(x) { matrix_toLatex(x) }
"ProjMulti_toLatex" <- function(x) { matrix_toLatex(x) }
"PrecisionOpMultiMatrix_toLatex" <- function(x) { matrix_toLatex(x) }

##
## Add toTL to Triplet R class
## ----------------------------- ##

"Triplet_toTL" <- function(x)
{
  Q = NULL
  if (isNamespaceLoaded("Matrix"))
  {
    Q = sparseMatrix(i=x$getRows(TRUE), j=x$getCols(TRUE), x=x$getValues(),
                     dims=c(x$getNRows()+1,x$getNCols()+1))
  }
  else
    cat("This requires the library 'Matrix' to be installed\n")
  Q
}

##
## Add toTL to Vario R class
## ----------------------------- ##

#' Convert a variogram into a data.frame
#'
#' @param x    Pointer to the Vario
#' @param idir Rank of the direction (0 based)
#' @param ivar Rank of the first variable (0 based)
#' @param jvar Rank of the second variable (0 based)
"Vario_toTL" <- function(x, idir=0, ivar=0, jvar=0)
{
  sw = x$getSwVec(idir, ivar, jvar, FALSE)
  hh = x$getHhVec(idir, ivar, jvar, FALSE)
  gg = x$getGgVec(idir, ivar, jvar, FALSE, FALSE, FALSE)

  vals = cbind(sw, hh, gg)
  df = data.frame(vals)
  names(df) = c("sw","hh","gg")
  df
}

"Vario_updateFromDF" <- function(vario, df, idir=0, ivar=0, jvar=0)
{
	ndir = vario$getNDir()
	nvar = vario$getNVar()
	if (idir < 0 || idir >= ndir) return
	if (ivar < 0 || ivar >= nvar) return
	if (jvar < 0 || jvar >= nvar) return
	nlag = vario$getNLagTotal(idir)
	if (dim(df)[1] != nlag) return

	vario$setSwVec(idir, ivar, jvar, df$sw)
	vario$setHhVec(idir, ivar, jvar, df$hh)
	vario$setGgVec(idir, ivar, jvar, df$gg)
	vario
}

##
## Add toTL to Krigtest_Res R class
## -------------------------------- ##

"Krigtest_Res_toTL" <- function(x)
{
  res = list(
      ndim = x$ndim,
      nvar = x$nvar,
      nech = x$nech,
      neq  = x$neq,
      nrhs = x$nech,
      nbgh = x$nbgh,
      xyz = matrix(VectorHelper_flatten(x$xyz), ncol=x$ndim, nrow=x$nech, byrow=FALSE),
      data = x$data,
      lhs = matrix(x$lhs, nrow=x$neq, ncol=x$neq, byrow=FALSE),
      rhs = matrix(x$rhs, nrow=x$neq, ncol=x$nvar, byrow=FALSE),
      wgt = matrix(x$wgt, nrow=x$neq, ncol=x$nvar, byrow=FALSE),
      var = matrix(x$var, nrow=x$nvar, ncol=x$nvar, byrow=FALSE),
      zam = x$zam
      )
  res
}

##
## Add toTL to Global_Result R class
## -------------------------------- ##

"Global_Result_toTL" <- function(x)
{
  res = list(
      ntot = x$ntot,
      np = x$np,
      ng = x$ng,
      surface  = x$surface,
      zest = x$zest,
      sse = x$sse,
      cvgeo = x$cvgeo,
      cvv = x$cvv,
      weights = x$weights$toTL()
      )
  res
}

##
## Add operator [] to Vario R class
## -------------------------------- ##

"varioArguments" <- function(res)
{
  nargs = length(res)

  idir = 0
  ivar = 0
  jvar = 0
  ilag = 0
  if (nargs == 1)
  {
    ilag = unlist(res[[1]])
  }
  else if (nargs == 2)
  {
    idir = unlist(res[[1]])
    ilag = unlist(res[[2]])
  }
  else if (nargs == 3)
  {
    ivar = unlist(res[[1]])
    jvar = unlist(res[[2]])
    ilag = unlist(res[[3]])
  }
  else if (nargs == 4)
  {
    idir = unlist(res[[1]])
    ivar = unlist(res[[2]])
    jvar = unlist(res[[3]])
    ilag = unlist(res[[4]])
  }

  res = list(idir=idir, ivar=ivar, jvar=jvar, ilag=ilag)
  res
}

"getVarioitem" <- function (x,i,j,...,drop=TRUE)
{
  vario  <- x
  args = list()
  if (deparse(substitute(i)) != "") args = append(args, list(i))
  if (deparse(substitute(j)) != "") args = append(args, list(j))
  dots = list(...)
  if (length(dots) > 0) args = append(args, dots)

  res = varioArguments(args)
  values = vario$getGgs(res$idir, res$ivar, res$jvar, res$ilag)
  values
}

"setVarioitem" <- function (x,i,j,...,value)
{
  vario <- x
  args = list()
  if (deparse(substitute(i)) != "") args = append(args, list(i))
  if (deparse(substitute(j)) != "") args = append(args, list(j))
  dots = list(...)
  if (length(dots) > 0) args = append(args, dots)

  res = varioArguments(args)
  vario$setGgs(res$idir, res$ivar, res$jvar, res$ilag, as.numeric(unlist(value)))
  vario
}

setMethod('[',    '_p_gstlrn__Vario',               getVarioitem)
setMethod('[<-',  '_p_gstlrn__Vario',               setVarioitem)

#"MatrixDense_create" <- function(mat)
#{
#  if (inherits(mat, "ExternalReference")) mat = slot(mat,"ref");
#  ;ans = .Call('R_swig_MatrixDense_create', mat, PACKAGE='gstlearn');
#  ans <- if (is.null(ans)) ans
#  else new("_p_gstlrn__Plane", ref=ans);
#
#  ans
#}
#attr(`MatrixDense_create`, 'returnType') = '_p_gstlrn__MatrixDense'
#attr(`MatrixDense_create`, "inputTypes") = c('_p_gstlrn__MatrixDense')
#class(`MatrixDense_create`) = c("SWIGFunction", class('MatrixDense_create'))

#"MatrixSparse_create" <- function(mat)
#{
#  if (inherits(mat, "ExternalReference")) mat = slot(mat,"ref");
#  ;ans = .Call('R_swig_MatrixSparse_create', mat, PACKAGE='gstlearn');
#  ans <- if (is.null(ans)) ans
#  else new("_p_Plane", ref=ans);
#
#  ans
#}
#attr(`MatrixSparse_create`, 'returnType') = '_p_gstlrn__MatrixSparse'
#attr(`MatrixSparse_create`, "inputTypes") = c('_p_gstlrn__MatrixSparse')
#class(`MatrixSparse_create`) = c("SWIGFunction", class('MatrixSparse_create'))

##
## Add fromTL to a some R classes
## ------------------------------ ##

"MatrixDense_fromTL" <- function(Robj)
{
	ncol = ncol(Robj)
	nrow = nrow(Robj)
	values = as.vector(Robj)
	gstobj = MatrixDense_createFromVD(values, nrow=nrow, ncol=ncol)
	gstobj
}

"Db_fromTL" <- function(Robj, coordnames=NULL)
{
	dat = Db()
	# Copy all the fields.
	# Note that any non-numeric character is convereted automatically (and silently)
	# into NA.
	for (field in names(Robj))
	   	dat[field] = suppressWarnings(as.numeric(unlist(Robj[field])))

	if (length(coordnames) > 0)
	{
		## Check names
		if (length(intersect(colnames(dat[]),coordnames))!=length(coordnames))
		{
   		    stop("Check the variable names: one or several of the supplied names are absent from the dataframe")
    	}
  	  	else
   		{
			## Add coordinates
  			err = dat$setLocators(names = coordnames, locatorType = ELoc_X(),
  			cleanSameLocator = TRUE)
  		}
  	}
	dat
}

"fromTL" <- function(Robj)
{
	gstobj = NULL
	if ("matrix" %in% class(Robj))
	{
		gstobj = MatrixDense_fromTL(Robj)
	}
	else if ("data.frame" %in% class(Robj))
	{
		gstobj = Db_fromTL(Robj)
	}
	gstobj
}

# Special function overloaded for plot.R
setMethod("plot", signature(x="_p_gstlrn__AMesh"),    function(x,y=missing,...) plot.mesh(x,...))
setMethod("plot", signature(x="_p_gstlrn__DbGrid"),   function(x,y=missing,...) plot.raster(x,...))
setMethod("plot", signature(x="_p_gstlrn__Db"),       function(x,y=missing,...) plot.symbol(x,...))
setMethod("plot", signature(x="_p_gstlrn__Polygons"), function(x,y=missing,...) plot.polygon(x,...))
setMethod("plot", signature(x="_p_gstlrn__Vario"),    function(x,y=missing,...) plot.vario(x,...))
setMethod("plot", signature(x="_p_gstlrn__Model"),    function(x,y=missing,...) plot.model(x,...))
setMethod("plot", signature(x="_p_gstlrn__Rule"),     function(x,y=missing,...) plot.rule(x,...))
setMethod("plot", signature(x="_p_gstlrn__AAnam"),    function(x,y=missing,...) plot.anam(x,...))

#Add methods of ModelCovList (base) to Model (derived) (in case inheritance didn t work)

addMethods("ModelCovList",c("ModelGeneric"))
addMethods("Model",c("ModelGeneric","ModelCovList"))

addMethods("CovAniso", c("ACov", "CovBase", "CovProportional"))
addMethods("CovList", c("ACov"))
addMethods("CovAnisoList", c("ACov","CovList"))

addMethods("Db", c("ASerializable"))
addMethods("DbGrid", c("ASerializable"))

# Shorten NamingConvention_getNameEncoded
NC_getNameEncoded = NamingConvention_getNameEncoded
%}
