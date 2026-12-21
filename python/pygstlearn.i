/******************************************************************************/
/*                                                                            */
/*                          gstlearn Python package                           */
/*                                                                            */
/* Copyright (c) (2023) MINES Paris / ARMINES                                 */
/* Authors: gstlearn Team                                                     */
/* Website: https://gstlearn.org                                              */
/* License: BSD 3-clause                                                      */
/*                                                                            */
/******************************************************************************/

%begin %{
// use the Python Stable ABI to target several Python versions at once
#define Py_LIMITED_API 0x030A0000 // Python 3.10 and up
%}

// Keep sync with PYTHON_PACKAGE_NAME in CMakeLists.txt
%module(directors="1") gstlearn // TODO : configure this using CMake configure_file

%feature(director) AFunction; // TODO : director for AFunction

// Note : Keep order in this file!

// Swig for Python doesn't like our assignment operators
%ignore *::operator=;

// https://stackoverflow.com/a/26035360/3952924
%import "doc/documentation.i"

//////////////////////////////////////////////////////////////
//    Specific typemaps and fragments for Python language   //
//////////////////////////////////////////////////////////////

// Include numpy interface for creating arrays

%{
  #define SWIG_FILE_WITH_INIT
%}
%include numpy.i
%init %{
  // Use a leading '_' to prevent this: https://github.com/numpy/numpy/issues/30122
  _import_array(); // Mandatory for using PyArray_* functions
%}

%include "typemaps_optional_python.i"
%include "typemaps_colID_python.i"
%include "typemaps_roleID_python.i"
%include "typemaps_multID_python.i"

%begin %{
// For converting NumPy integers to C++ integers
// https://github.com/swig/swig/issues/888
#define SWIG_PYTHON_CAST_MODE
// For isnan
#include <cmath>
// For isinf
#include <math.h>
// For numeric_limits
#include <limits>
// For cout
#include <iostream>

// Look below (python code) for integer NaN (inan definition)
#if defined(_WIN32) || defined(_WIN64)
  #define NPY_INT_TYPE       NPY_INT32
  #define NPY_INT_OUT_TYPE   int
  #define NPY_INT_NA         std::numeric_limits<NPY_INT_OUT_TYPE>::min()
#else // Linux or MacOS
  #define NPY_INT_TYPE       NPY_INT64
  #define NPY_INT_OUT_TYPE   int64_t
  #define NPY_INT_NA         std::numeric_limits<NPY_INT_OUT_TYPE>::min()
#endif

#define NPY_DOUBLE_NA        std::numeric_limits<double>::quiet_NaN()
#define NPY_FLOAT_NA         static_cast<float>(std::nan(""))
%}

%fragment("ToCpp", "header")
{
  int isNumericVector(PyObject* obj)
  {
    if (PySequence_Check(obj) || PyArray_CheckExact(obj))
    {
      int size = (int)PySequence_Length(obj);
      for (int i = 0; i < size; ++i)
      {
        PyObject* item = PySequence_GetItem(obj, i);
        if (!PyNumber_Check(item))
          return SWIG_TypeError;
        Py_DECREF(item);
      }
      return SWIG_OK;
    }
    return SWIG_TypeError;
  }
  int isStringVector(PyObject* obj)
  {
    if (PySequence_Check(obj) || PyArray_CheckExact(obj))
    {
      int size = (int)PySequence_Length(obj);
      for (int i = 0; i < size; ++i)
      {
        PyObject* item = PySequence_GetItem(obj, i);
        if (!PyUnicode_Check(item))
          return SWIG_TypeError;
        Py_DECREF(item);
      }
      return SWIG_OK;
    }
    return SWIG_TypeError;
  }

  template <typename Type> int convertToCpp(PyObject* obj, Type& value);

  template <> int convertToCpp(PyObject* obj, Id& value)
  {
    // Test argument
    if (obj == NULL) return SWIG_TypeError;

    int myres = SWIG_AsVal_long_SS_long(obj, &value);
    //std::cout << "convertToCpp(int): value=" << value << std::endl;
    if (SWIG_IsOK(myres) || myres == SWIG_OverflowError)
    {
      if (myres == SWIG_OverflowError || value == NPY_INT_NA) // NaN, Inf or out of bound value becomes NA
      {
        value = getNA<Id>();
      }
      myres = SWIG_OK;
    }
    return myres;
  }
  template <> int convertToCpp(PyObject* obj, double& value)
  {
    // Test argument
    if (obj == NULL) return SWIG_TypeError;

    int myres = SWIG_AsVal_double(obj, &value);
    //std::cout << "convertToCpp(double): value=" << value << std::endl;
    if (SWIG_IsOK(myres))
    {
      if (std::isnan(value) || std::isinf(value))
        value = getNA<double>();
    }
    return myres;
  }
  template <> int convertToCpp(PyObject* obj, String& value)
  {
    // Test argument
    if (obj == NULL) return SWIG_TypeError;

    int myres = SWIG_AsVal_std_string(obj, &value);
    //std::cout << "convertToCpp(String): value=" << value << std::endl;
    // No undefined
    return myres;
  }
  template <> int convertToCpp(PyObject* obj, float& value)
  {
    // Test argument
    if (obj == NULL) return SWIG_TypeError;

    int myres = SWIG_AsVal_float(obj, &value);
    //std::cout << "convertToCpp(float): value=" << value << std::endl;
    if (SWIG_IsOK(myres))
    {
      if (std::isnan(value) || std::isinf(value))
        value = getNA<float>();
    }
    return myres;
  }
  template <> int convertToCpp(PyObject* obj, UChar& value)
  {
    // Test argument
    if (obj == NULL) return SWIG_TypeError;

    long v = 0;
    int myres = SWIG_AsVal_long(obj, &v);
    //std::cout << "convertToCpp(UChar): value=" << v << std::endl;
    if (myres == SWIG_OverflowError ||
        v < std::numeric_limits<UChar>::min() ||
        v > std::numeric_limits<UChar>::max()) // Out of bound value is error (no NA for UChar)
    {
      myres = SWIG_OverflowError;
    }
    else if (!SWIG_IsOK(myres) || v == NPY_INT_NA) // NaN or Inf is error (no NA for UChar)
    {
      myres = SWIG_TypeError;
    }
    else
    {
      value = static_cast<UChar>(v);
    }
    return myres;
  }
  template <> int convertToCpp(PyObject* obj, bool& value)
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

  template <typename Vector>
  int vectorToCpp(PyObject* obj, Vector& vec)
  {
    // Type definitions
    using ValueType = typename Vector::value_type;
    vec.clear();

    // Test argument
    if (obj == NULL) return SWIG_TypeError;
    if (obj == Py_None) return SWIG_NullReferenceError;

    // Conversion
    int myres = SWIG_OK;
    int size = (int)PySequence_Length(obj);
    if (size < 0)
    {
      // Not a sequence (maybe a single value ?)
      ValueType value;
      // Clear Python error indicator
      PyErr_Restore(NULL, NULL, NULL);
      // Try to convert
      myres = convertToCpp(obj, value);
      if (SWIG_IsOK(myres))
        vec.push_back(value);
    }
    else if (size > 0)
    {
      // Real sequence
      vec.reserve(size);
      for (int i = 0; i < size && SWIG_IsOK(myres); i++)
      {
        PyObject* item = PySequence_GetItem(obj, i);
        // Test numpy array items
        if (PyArray_Check(item))
        {
          PyArrayObject* arr = (PyArrayObject*)item;
          int ndim = PyArray_NDIM(arr);
          npy_intp* shape = PyArray_SHAPE(arr);
          //std::cout << "ndim = " << ndim << " shape[0] = " << shape[0] << " shape[1] = " << shape[1] << std::endl;
          if (ndim == 1 && shape[0] == 1)
          {
            // Extract the scalar (don't know why my itemptr must be a const char*)
            PyObject* scalar = PyArray_GETITEM(arr, (const char*)PyArray_GETPTR1(arr, 0));
            Py_DECREF(item);
            item = scalar;
          }
          else if (ndim == 2 && (shape[0] == 1 || shape[1] == 1))
          {
            // Extract the scalar (don't know why my itemptr must be a const char*)
            PyObject* scalar = PyArray_GETITEM(arr, (const char*)PyArray_GETPTR2(arr,0,0));
            Py_DECREF(item);
            item = scalar;
          }
          else
          {
            // error
            std::cerr << "Only 1-column numpy arrays are accepted!" << std::endl;
            Py_DECREF(item);
            return SWIG_TypeError;
          }
        }

        ValueType value;
        myres = convertToCpp(item, value);
        if (SWIG_IsOK(myres))
          vec.push_back(value);
        Py_DECREF(item);
      }
    }
    // else size is zero (empty vector)
    return myres;
  }

  template <typename VectorVector>
  int vectorVectorToCpp(PyObject* obj, VectorVector& vvec)
  {
    // Type definitions
    using InputVector = typename VectorVector::value_type;
    vvec.clear();

    // Test argument
    if (obj == NULL) return SWIG_TypeError;
    if (obj == Py_None) return SWIG_NullReferenceError;

    // Conversion
    int myres = SWIG_OK;
    int size = (int)PySequence_Length(obj);
    if (size < 0)
    {
      // Not a sequence
      InputVector vec;
      // Clear Python error indicator
      PyErr_Restore(NULL, NULL, NULL);
      // Try to convert
      myres = vectorToCpp(obj, vec);
      if (SWIG_IsOK(myres))
        vvec.push_back(vec);
    }
    else if (size > 0)
    {
      for (int i = 0; i < size && SWIG_IsOK(myres); i++)
      {
        PyObject* item = PySequence_GetItem(obj, i);
        InputVector vec;
        myres = vectorToCpp(item, vec);
        if (SWIG_IsOK(myres))
          vvec.push_back(vec);
        Py_DECREF(item);
      }
    }
    // else size is zero (empty vector)
    return myres;
  }

  int matrixDenseToCpp(PyObject* obj, gstlrn::MatrixDense& mat)
  {
    mat.resize(0, 0);
    if (obj == NULL) return SWIG_TypeError;
    if (obj == Py_None) return SWIG_NullReferenceError;

    // Conversion
    gstlrn::VectorVectorDouble vvec;
    int myres = SWIG_OK;
    int size = (int)PySequence_Length(obj);
    if (size < 0)
    {
      // Not a sequence
      gstlrn::VectorDouble vec;
      // Clear Python error indicator
      PyErr_Restore(NULL, NULL, NULL);
      // Try to convert
      myres = vectorToCpp(obj, vec);
      if (SWIG_IsOK(myres))
        vvec.push_back(vec);
    }
    else if (size > 0)
    {
      for (int i = 0; i < size && SWIG_IsOK(myres); i++)
      {
        PyObject* item = PySequence_GetItem(obj, i);
        gstlrn::VectorDouble vec;
        myres = vectorToCpp(item, vec);
        if (SWIG_IsOK(myres))
          vvec.push_back(vec);
        Py_DECREF(item);
      }
    }
    // Convert VVD to Matrix
    if (! vvec.empty())
      mat.resetFromVVD(vvec);
    else
      myres = SWIG_TypeError;

    // else size is zero (empty vector)
    return myres;
  }

  void convertIndices(PyObject* obj, std::vector<int>& vec)
  {
    // Initialize output vector
    vec.clear();

    // Get the dtype
    PyArrayObject* array = reinterpret_cast<PyArrayObject*>(obj);
    if (array == nullptr) return;
    int npt = PyArray_TYPE(array);

    PyArrayObject* indices_array = (PyArrayObject *) PyArray_FROM_OTF(obj, npt, NPY_ARRAY_IN_ARRAY);
    switch(npt)
    {
      case NPY_INT32 :
      {
        int32_t* indices = (int32_t*) PyArray_DATA(indices_array);
        auto ni = PyArray_Size((PyObject*)(indices_array));
        vec.resize(ni);
        for (int i=0 ; i < ni; i++)
          vec[i] = indices[i];
        break;
      }
      case NPY_INT64 :
      {
        int64_t* indices = (int64_t*) PyArray_DATA(indices_array);
        auto ni = PyArray_Size((PyObject*)(indices_array));
        vec.resize(ni);
        for (int i=0 ; i < ni; i++)
          vec[i] = static_cast<int>(indices[i]);
        break;
      }
      default :
      {
        messerr("Wrong types in numpy array of indices");
        break;
      }
    }
    Py_XDECREF(indices_array);
  }

  int matrixSparseToCpp(PyObject* obj, gstlrn::MatrixSparse& mat)
  {
    if (obj == NULL) return SWIG_TypeError;
    if (obj == Py_None) return SWIG_NullReferenceError;

    // Extract dimension of matrices

    if (! PyObject_HasAttrString(obj, "shape")) {
      // Not an object to be translated
      return SWIG_TypeError;
    }
    PyObject *shape = PyObject_GetAttrString(obj, "shape");
    if (!shape || !PyTuple_Check(shape) || PyTuple_Size(shape) != 2) {
      messerr("Could not extract shape from sparse matrix");
      return SWIG_TypeError;
    }
    auto nrows = PyLong_AsLong(PyTuple_GetItem(shape, 0));
    auto ncols = PyLong_AsLong(PyTuple_GetItem(shape, 1));

    // Reading the storage format
    PyObject* format_obj = PyObject_GetAttrString(obj, "format");
    if (!format_obj) return SWIG_TypeError;
    const char* format_str = PyUnicode_AsUTF8AndSize(format_obj, nullptr);
    if (!format_str) return SWIG_TypeError;

    // Recover 'data' information
    PyObject* data_obj = PyObject_GetAttrString(obj, "data");
    if (!data_obj) {
      messerr("Could not extract information from sparse matrix");
      return SWIG_TypeError;
    }
    PyArrayObject* data_array = nullptr;
    data_array = (PyArrayObject *) PyArray_FROM_OTF(data_obj, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
    double* values = (double*) PyArray_DATA(data_array);

    // Number of non empty cells
    auto nnz = PyArray_DIM(data_array, 0);

    // Reading 'row' and 'col' or 'indices' and 'indptr' information
    // And build rows and cols indices vectors for creating triplets
    std::vector<int> rows(nnz);
    std::vector<int> cols(nnz);
    if (strcmp(format_str, "coo") != 0)
    {
      // The format is CSC or CSR
      std::vector<int> vindc;
      std::vector<int> viptr;
      PyObject* indices_obj = PyObject_GetAttrString(obj, "indices");
      PyObject* indptr_obj  = PyObject_GetAttrString(obj, "indptr");

      if (strcmp(format_str, "csc") == 0)
      {
        // The format is CSC
        convertIndices(indices_obj, rows);
        convertIndices(indptr_obj, viptr);
        convertIndptrToIndices(ncols, viptr.data(), cols.data());
      }
      else
      {
        // The format is CSR
        convertIndices(indices_obj, cols);
        convertIndices(indptr_obj, viptr);
        convertIndptrToIndices(nrows, viptr.data(), rows.data());
      }
    }
    else
    {
      // The format is COO
      PyObject* rows_obj = PyObject_GetAttrString(obj, "row");
      PyObject* cols_obj = PyObject_GetAttrString(obj, "col");

      convertIndices(rows_obj, rows);
      convertIndices(cols_obj, cols);
    }

    if (rows.size() != cols.size() || (int)rows.size() != nnz) {
      // Strange error that should never occur
      messerr("Wrong sparse matrix format");
      return SWIG_TypeError;
    }

    NF_Triplet NFT;
    for (int i = 0; i < nnz; i++)
      NFT.add(rows[i], cols[i], values[i]);
    NFT.force(nrows, ncols);
    mat.resize(nrows, ncols);
    mat.resetFromTriplet(NFT);

    Py_XDECREF(data_array);

    return SWIG_OK;
  }
}

%typecheck(SWIG_TYPECHECK_UINT8) UChar {}

namespace gstlrn
{

// Add numerical vector typecheck typemaps for dispatching functions
%typemap(typecheck, noblock=1, fragment="ToCpp", precedence=SWIG_TYPECHECK_DOUBLE_ARRAY) const VectorInt&,    VectorInt,
                                                                                         const VectorDouble&, VectorDouble,
                                                                                         const VectorUChar&,  VectorUChar,
                                                                                         const VectorBool&,   VectorBool
{
  $1 = SWIG_CheckState(isNumericVector($input));
}

%typemap(typecheck, noblock=1, fragment="ToCpp", precedence=SWIG_TYPECHECK_DOUBLE_ARRAY)
VectorNumT<double>&&,
VectorNumT<float>&&,
VectorNumT<long long>&&,
VectorNumT<UChar>&&,
VectorNumT<bool>&&
{
  $1 = SWIG_CheckState(isNumericVector($input));
}

%typemap(typecheck, noblock=1, fragment="ToCpp",
         precedence=SWIG_TYPECHECK_DOUBLE_ARRAY)
VectorT<UChar>&&
{
  $1 = SWIG_CheckState(isNumericVector($input));
}

%typemap(typecheck, noblock=1, fragment="ToCpp",
         precedence=SWIG_TYPECHECK_STRING_ARRAY)
VectorString&&,
VectorT<String>&&
{
  $1 = SWIG_CheckState(isStringVector($input));
}

// Add generic vector typecheck typemaps for dispatching functions
%typemap(typecheck, noblock=1, fragment="ToCpp", precedence=SWIG_TYPECHECK_STRING_ARRAY) const VectorString&, VectorString
{
  $1 = SWIG_CheckState(isStringVector($input));
}

%fragment("FromCpp", "header")
{
  template <typename Type> NPY_TYPES numpyType();
  template <> NPY_TYPES numpyType<Id>()      { return NPY_INT_TYPE; }
  template <> NPY_TYPES numpyType<double>()  { return NPY_DOUBLE; }
  template <> NPY_TYPES numpyType<String>()  { return NPY_STRING; }
  template <> NPY_TYPES numpyType<float>()   { return NPY_FLOAT; }
  template <> NPY_TYPES numpyType<UChar>()   { return NPY_UBYTE; }
  template <> NPY_TYPES numpyType<bool>()    { return NPY_BOOL; }

  template<typename Type> struct TypeHelper;
  template <> struct TypeHelper<Id>     { static bool hasFixedSize() { return true; } };
  template <> struct TypeHelper<double> { static bool hasFixedSize() { return true; } };
  template <> struct TypeHelper<String> { static bool hasFixedSize() { return false; } };
  template <> struct TypeHelper<float>  { static bool hasFixedSize() { return true; } };
  template <> struct TypeHelper<UChar>  { static bool hasFixedSize() { return true; } };
  template <> struct TypeHelper<bool>   { static bool hasFixedSize() { return true; } };
  template <typename Type> bool hasFixedSize() { return TypeHelper<Type>::hasFixedSize(); }

  template <typename InputType> struct OutTraits;
  template <> struct OutTraits<Id>      { using OutputType = NPY_INT_OUT_TYPE; };
  template <> struct OutTraits<double>  { using OutputType = double; };
  template <> struct OutTraits<String>  { using OutputType = const char*; };
  template <> struct OutTraits<float>   { using OutputType = float; };
  template <> struct OutTraits<UChar>   { using OutputType = UChar; };
  template <> struct OutTraits<bool>    { using OutputType = bool; };

  template <typename Type> typename OutTraits<Type>::OutputType convertFromCpp(const Type& value);
  template <> NPY_INT_OUT_TYPE convertFromCpp(const Id& value)
  {
    //std::cout << "convertFromCpp(int): value=" << value << std::endl;
    NPY_INT_OUT_TYPE vres = static_cast<NPY_INT_OUT_TYPE>(value);
    if (isNA<Id>(value))
      vres = NPY_INT_NA;
    return vres;
  }
  template <> double convertFromCpp(const double& value)
  {
    //std::cout << "convertFromCpp(double): value=" << value << std::endl;
    if (isNA<double>(value))
      return NPY_DOUBLE_NA;
    return value;
  }
  template <> const char* convertFromCpp(const String& value)
  {
    //std::cout << "convertFromCpp(String): value=" << value << std::endl;
    return value.c_str(); // No special conversion provided
  }
  template <> float convertFromCpp(const float& value)
  {
    //std::cout << "convertFromCpp(float): value=" << value << std::endl;
    if (isNA<float>(value))
      return NPY_FLOAT_NA;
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

  template <typename Type> PyObject* objectFromCpp(const Type& value);
  template <> PyObject* objectFromCpp(const Id& value)
  {
    return PyLong_FromLongLong(convertFromCpp(value));
  }
  template <> PyObject* objectFromCpp(const double& value)
  {
    return PyFloat_FromDouble(convertFromCpp(value));
  }
  template <> PyObject* objectFromCpp(const String& value)
  {
    return PyUnicode_FromString(convertFromCpp(value));
  }
  template <> PyObject* objectFromCpp(const float& value)
  {
    return PyFloat_FromDouble(static_cast<double>(convertFromCpp(value)));
  }
  template <> PyObject* objectFromCpp(const UChar& value)
  {
    return PyLong_FromLong(static_cast<long>(convertFromCpp(value)));
  }
  template <> PyObject* objectFromCpp(const bool& value)
  {
    return PyBool_FromLong(static_cast<long>(convertFromCpp(value)));
  }

  template <typename Vector>
  int vectorFromCpp(PyObject** obj, const Vector& vec)
  {
    // Type definitions
    int myres = SWIG_TypeError;
    using SizeType = typename Vector::size_type;
    using InputType = typename Vector::value_type;

    // Special case for VectorBool
    // VectorBool is stored as VectorT<UChar>, but must be exported
    // as a NumPy boolean array.
    if constexpr (std::is_same_v<Vector, VectorBool>)
    {
      SizeType size = vec.size();
      npy_intp dims[1] = { static_cast<npy_intp>(size) };

      PyArray_Descr* descr = PyArray_DescrFromType(NPY_BOOL);
      *obj = PyArray_NewFromDescr(&PyArray_Type,
                                  descr,
                                  1,
                                  dims,
                                  NULL,
                                  NULL,
                                  0,
                                  NULL);

      if (*obj != NULL)
      {
        bool* array_ptr =
          static_cast<bool*>(
            PyArray_DATA(reinterpret_cast<PyArrayObject*>(*obj)));

        std::transform(
          vec.cbegin(),
          vec.cend(),
          array_ptr,
          [](const auto& value) { return value != 0; });

        myres = SWIG_OK;
      }
    }
    // General case
    else if (hasFixedSize<InputType>())
    {
      // Convert to 1D NumPy array
      using OutputType = typename OutTraits<InputType>::OutputType;
      SizeType size = vec.size();
      npy_intp dims[1] = { static_cast<npy_intp>(size) };

      PyArray_Descr* descr = PyArray_DescrFromType(numpyType<InputType>());
      *obj = PyArray_NewFromDescr(&PyArray_Type,
                                  descr,
                                  1,
                                  dims,
                                  NULL,
                                  NULL,
                                  0,
                                  NULL);

      if (*obj != NULL)
      {
        OutputType* array_ptr =
          static_cast<OutputType*>(
            PyArray_DATA(reinterpret_cast<PyArrayObject*>(*obj)));

        std::transform(
          vec.cbegin(),
          vec.cend(),
          array_ptr,
          convertFromCpp<InputType>);

        myres = SWIG_OK;
      }
    }
    else
    {
      // Convert to a tuple using standard std_vector
      auto vec2 = vec.getVector();
      SizeType size = vec2.size();

      for (SizeType i = 0; i < size; i++)
      {
        vec2[i] = convertFromCpp(vec2[i]);
      }

      // Convert to tuple
      *obj = swig::from(vec.getVector());
      myres = (*obj) == NULL ? SWIG_TypeError : SWIG_OK;
    }

    return myres;
  }

  template <typename VectorVector>
  int vectorVectorFromCpp(PyObject** obj, const VectorVector& vec)
  {
    // Type definitions
    int myres = SWIG_TypeError;
    using SizeType = typename VectorVector::size_type;
    using VectorType = typename VectorVector::value_type;
    using InputType = typename VectorType::value_type;
    using OutputType = typename OutTraits<InputType>::OutputType;

    // Check if empty
    if (vec.empty())
    {
      VectorType v; // Create an empty 1D NumPy array
      return vectorFromCpp(obj, v);
    }

    // Check the size of sub-vectors
    bool same_size = true;
    SizeType size = vec.at(0).size();
    for(auto v : vec)
    {
      if (same_size)
        same_size = (v.size() == size);
    }

    // Conversion
    if (same_size && hasFixedSize<InputType>()) // Convert to a 2D NumPy array
    {
      SizeType size2 = vec.size();
      npy_intp dims[2] = { (npy_intp)size2, (npy_intp)size };
      *obj = PyArray_SimpleNew(2, dims, numpyType<InputType>());
      if (*obj != NULL)
      {
        OutputType* array_ptr = (OutputType*) PyArray_DATA((PyArrayObject*)(*obj));
        for (auto v : vec)
        {
          std::transform(v.cbegin(), v.cend(), array_ptr, convertFromCpp<InputType>);
          array_ptr += size;
        }
        myres = SWIG_OK;
      }
    }
    else // Convert to a list of 1D NumPy array (fixed item size) or tuple (no item size)
    {
      // https://stackoverflow.com/questions/36050713/using-py-buildvalue-to-create-a-list-of-tuples-in-c
      *obj = PyList_New(0);
      if(*obj != NULL)
      {
        myres = SWIG_OK;
        SizeType size2 = vec.size();
        for(SizeType i = 0; i < size2 && SWIG_IsOK(myres); i++)
        {
          PyObject* tuple;
          myres = vectorFromCpp(&tuple, vec.at(i));
          if (SWIG_IsOK(myres))
            myres = PyList_Append(*obj, tuple);
        }
      }
    }

    return myres;
  }

  int matrixDenseFromCpp(PyObject** obj, const gstlrn::MatrixDense& mat)
  {
    // Conversion to a 2D numpy array
    npy_intp dims[2] = { static_cast<npy_intp>(mat.getNRows()), static_cast<npy_intp>(mat.getNCols()) };
    *obj = PyArray_SimpleNew(2, dims, numpyType<double>());
    if (*obj == NULL) return SWIG_TypeError;

    if (!mat.empty())
    {
      double* array_ptr = (double*) PyArray_DATA((PyArrayObject*)(*obj));
      for (auto v : mat.getValues(false))
      {
        *array_ptr = convertFromCpp(v);
        array_ptr += 1;
      }
    }
    return SWIG_OK;
  }

  int matrixDenseFromCppCreate(PyObject** obj, const gstlrn::MatrixDense& mat)
  {
    *obj = SWIG_NewPointerObj((void*) new gstlrn::MatrixDense(mat), SWIGTYPE_p_gstlrn__MatrixDense, 0);
    int myres = (*obj) == NULL ? SWIG_TypeError : SWIG_OK;
    return myres;
  }

  int matrixSparseFromCpp(PyObject** obj, const gstlrn::MatrixSparse& mat)
  {
    if (mat.empty())
      return SWIG_OK;

    // Conversion to a 2D numpy array
    auto nrows = mat.getNRows();
    auto ncols = mat.getNCols();

    NF_Triplet NFT = mat.getMatrixToTriplet();
    const npy_intp nnz = static_cast<npy_intp>(NFT.getNElements());

    // Create 1D NumPy arrays for row indices, column indices, and values
    npy_intp dim[1] = {nnz};
    PyObject *py_data_array = PyArray_SimpleNew(1, dim, NPY_DOUBLE);
    PyObject *py_rows_array = PyArray_SimpleNew(1, dim, NPY_INT);
    PyObject *py_cols_array = PyArray_SimpleNew(1, dim, NPY_INT);
    if (!py_data_array || !py_rows_array || !py_cols_array) return SWIG_TypeError;

    // Copy data from C++ vectors to NumPy arrays
    double* data_ptr = (double *) PyArray_DATA((PyArrayObject*)py_data_array);
    int*    rows_ptr = (int    *) PyArray_DATA((PyArrayObject*)py_rows_array);
    int*    cols_ptr = (int    *) PyArray_DATA((PyArrayObject*)py_cols_array);

    for (npy_intp i = 0; i < nnz; ++i)
    {
      rows_ptr[i] = static_cast<int>(NFT.getRow(i));
      cols_ptr[i] = static_cast<int>(NFT.getCol(i));
      data_ptr[i] = NFT.getValue(i);
    }

    // Import scipy.sparse and call coo_matrix
    PyObject *scipy_sparse = PyImport_ImportModule("scipy.sparse");
    PyObject *coo_matrix = PyObject_GetAttrString(scipy_sparse, "coo_matrix");
    PyObject* args = Py_BuildValue("((O, (O, O)), (i, i))", py_data_array, py_rows_array, py_cols_array, nrows, ncols);

    // Create the Sparse matrix
    PyObject* result = PyObject_CallObject(coo_matrix, args);
    if (!result)
    {
      PyErr_Print();
      messerr("Failed to create coo_matrix from data");
      return SWIG_TypeError;
    }

    Py_DECREF(py_data_array);
    Py_DECREF(py_rows_array);
    Py_DECREF(py_cols_array);

    *obj = result;
    return SWIG_OK;
  }

  int matrixSparseFromCppCreate(PyObject** obj, const gstlrn::MatrixSparse& mat)
  {
    *obj = SWIG_NewPointerObj((void*) new gstlrn::MatrixSparse(mat), SWIGTYPE_p_gstlrn__MatrixSparse, 0);
    int myres = (*obj) == NULL ? SWIG_TypeError : SWIG_OK;
    return myres;
  }
}

//////////////////////////////////////////////////////////////
//                Specific additionnal typemaps             //
//////////////////////////////////////////////////////////////


// Typemap IN pour accepter un pandas.DataFrame
%typemap(in) std::map<std::string, std::vector<double, std::allocator<double> > > *  {
  if (!PyObject_HasAttrString($input, "columns") || !PyObject_HasAttrString($input, "__getitem__")) {
      PyErr_SetString(PyExc_TypeError, "Expected a pandas.DataFrame");
      return NULL;
  }

  $1 = new std::map<std::string, std::vector<double>>();

  PyObject *columns = PyObject_GetAttrString($input, "columns");
  PyObject *iter = PyObject_GetIter(columns);
  if (!iter) {
      PyErr_SetString(PyExc_TypeError, "Could not iterate DataFrame columns");
      Py_DECREF(columns);
      return NULL;
  }

  PyObject *col;
  while ((col = PyIter_Next(iter))) {
      const char *colname = PyUnicode_AsUTF8AndSize(col, nullptr);
      PyObject *series = PyObject_GetItem($input, col);
      PyObject *values = PyObject_GetAttrString(series, "values");

      Py_ssize_t len = PyObject_Length(values);
      std::vector<double> vec;
      for (Py_ssize_t i = 0; i < len; ++i) {
          PyObject *item = PySequence_GetItem(values, i);
          double val = PyFloat_AsDouble(item);
          Py_DECREF(item);
          vec.push_back(val);
      }

      (*$1)[colname] = vec;

      Py_DECREF(values);
      Py_DECREF(series);
      Py_DECREF(col);
  }

  Py_DECREF(iter);
  Py_DECREF(columns);
}

%typemap(freearg) std::map<std::string, std::vector<double, std::allocator<double> > > * {
  delete $1;
}

// This for automatically converting Python strings to NamingConvention

%typemap(in) NamingConvention, NamingConvention &, const NamingConvention, const NamingConvention &
    (NamingConvention tmp)
{
  String value;
  NamingConvention *localNC = &tmp;
  int myres = SWIG_AsVal_std_string($input, &value);
  if (SWIG_IsOK(myres))
  {
    tmp = NamingConvention(value);
  }
  else
  {
    myres = SWIG_ConvertPtr($input, (void **)(&localNC), SWIGTYPE_p_gstlrn__NamingConvention,  0  | 0);
    if (!SWIG_IsOK(myres)) {
      %argument_fail(myres, "$type", $symname, $argnum);
    }
    if (!localNC) {
      SWIG_exception_fail(SWIG_ArgError(myres), "in method $symname, invalid null reference of type $type");
    }
  }
  $1 = localNC;
}

%typemap(typecheck, precedence=SWIG_TYPECHECK_STRING) const std::string_view {
  $1 = PyUnicode_Check($input) || PyBytes_Check($input);
}
}//namespace gstlrn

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

%{
#include <algorithm>
#include <string>
#include <sstream>

void write_f(const char * str)
{
  PySys_FormatStdout("%s", str);
}

void warn_f(const char * str)
{
  PySys_FormatStdout("%s", str);
}

void read_f(const char * str, char * out)
{
  message("%s :",str);
  char line[10000];
  while (fgets(line,10000,stdin) == NULL);
  (void) strcpy(out,line);
  out[strlen(out)-1] = '\0';
}

void exit_f(void)
{
  exit(0);
}
%}

%init %{
  redefine_message(write_f);
  redefine_exit(exit_f);
%}

namespace gstlrn {

// Do not use VectorInt here
%extend VectorT<String> {
  std::string __repr__() {  return $self->toString(); }
}
%extend VectorNumT<long long> {
  std::string __repr__() {  return $self->toString(); }
}
%extend VectorNumT<double> {
  std::string __repr__() {  return $self->toString(); }
}
%extend VectorNumT<float> {
  std::string __repr__() {  return $self->toString(); }
}
%extend VectorT<UChar> {
  std::string __repr__() {  return $self->toString(); }
}
%extend VectorT<unsigned char>{
  std::string __repr__() {  return $self->toString(); }
}
%extend VectorT<std::string>{
  std::string __repr__() {  return $self->toString(); }
}
%extend VectorNumT<VectorNumT<long long> > {
  std::string __repr__() {  return $self->toString(); }
}
%extend VectorNumT<VectorNumT<double> >{
  std::string __repr__() {  return $self->toString(); }
}
%extend VectorCategory {
  std::string __repr__() {  return $self->toString(); }
}

} // namespace gstlrn

%include ../swig/toString.i
%include ../swig/generated_python.i

//////////////////////////////////////////////////////////////
//       Add target language additional features below      //
//////////////////////////////////////////////////////////////

%pythoncode %{

import gstlearn as gl
import numpy as np
import os
import sys
from collections.abc import Iterable

## Version and authors
from gstlearn.version import __version__
from gstlearn.version import __author__

## Numpy default integer type could be different according the OS (int64 or int32)
## https://stackoverflow.com/questions/36278590/numpy-array-dtype-is-coming-as-int32-by-default-in-a-windows-10-64-bit-machine
## Remind that there is no standard NaN for integers in Python
## We cannot use std::numeric_limits<int>::quiet_NaN() in C++
## But we can use the minimum signed integer value as follow

import os
## Integer NaN custom value
if os.name == 'nt':         # Windows
  inan = -2147483648
else:                       # Others
  inan = -sys.maxsize - 1

## isNaN custom function
def isNaN(value):
  if (type(value).__module__ == np.__name__): # Numpy type
    if (np.dtype(value) == 'intc' or np.dtype(value) == 'int64' or np.dtype(value) == 'int32'):
      return value == gl.inan
  else:
    if (type(value).__name__ == 'int'):
      return value == gl.inan
  return np.isnan(value)


## Add operator [] to VectorXXX class [0-based index] ##
## -------------------------------------------------- ##

def setitem(self, idx, item):
  if idx < 0 or idx >= self.length():
    raise IndexError("Index out or range")
  self.setAt(idx,item)

def getitem(self, idx):
  if idx < 0 or idx >= self.length():
    raise IndexError("Index out or range")
  return self.getAt(idx)

setattr(gl.VectorDouble,       "__getitem__", getitem)
setattr(gl.VectorDouble,       "__setitem__", setitem)
setattr(gl.VectorInt,          "__getitem__", getitem)
setattr(gl.VectorInt,          "__setitem__", setitem)
setattr(gl.VectorString,       "__getitem__", getitem)
setattr(gl.VectorString,       "__setitem__", setitem)
setattr(gl.VectorFloat,        "__getitem__", getitem)
setattr(gl.VectorFloat,        "__setitem__", setitem)
setattr(gl.VectorUChar,        "__getitem__", getitem)
setattr(gl.VectorUChar,        "__setitem__", setitem)
setattr(gl.VectorBool,         "__getitem__", getitem)
setattr(gl.VectorBool,         "__setitem__", setitem)
setattr(gl.VectorVectorDouble, "__getitem__", getitem)
setattr(gl.VectorVectorDouble, "__setitem__", setitem)
setattr(gl.VectorVectorInt,    "__getitem__", getitem)
setattr(gl.VectorVectorInt,    "__setitem__", setitem)
setattr(gl.VectorVectorFloat,  "__getitem__", getitem)
setattr(gl.VectorVectorFloat,  "__setitem__", setitem)

## Override operator [] for the Db class ##
## ------------------------------------- ##
# Thanks to Nicolas Desassis & Fabien Ors:

def has_one_element(x):
    """Check if the argument is a scalar or a single string or a
    tuple/list/array having only one element"""
    if isinstance(x, Iterable) and not isinstance(x, (str, bytes)):
        return len(x) == 1
    return True  # scalaire

def is_list_type(mylist, types):
    """Check if an input is an iterable (tuple, list or numpy array) containing
       elements of only a given type"""
    all_type = True
    if not(isinstance(mylist,(tuple, list, np.ndarray))):
        all_type = False
    i = 0
    while all_type and i<len(mylist):
        if not(isinstance(mylist[i], types)):
               all_type = False
        i += 1
    return all_type

def check_nrows(db, nrows):
    """Check whether nrows is a multiple of active samples (when useSel is True)
    or total samples (when useSel is False), and return (use_sel, multiplicity)."""
    use_sel = bool(getattr(db, "useSel", False))
    n_ref = int(db.getNSample(use_sel))

    if nrows <= 0:
        raise ValueError("Input table must have at least one row.")

    if n_ref > 0:
        if nrows % n_ref == 0:
            return use_sel, nrows // n_ref
        raise ValueError(
            f"Dimension error: number of rows ({nrows}) must be a multiple of "
            f"{'active' if use_sel else 'total'} samples ({n_ref})."
        )

    return use_sel, 1


def find_column_names(self, columns):
    """Extract names of columns from Db, given different possible types of arguments:
        names, indices, or locator"""
    if isinstance(columns, str) or is_list_type(columns, (str, np.str_)): #get variable(s) by name
        names = self.identifyNames(np.atleast_1d(columns))

    elif isinstance(columns, (int, np.int_)):
        names = self.getName(columns)

    elif isinstance(columns, slice):
        Nmax = self.getNColumn()
        names = []
        for i in range(Nmax)[columns]:
            names.append(self.getName(i))

    elif is_list_type(columns, (int, np.int_)):
        names = []
        Nfields = self.getNColumn()
        for i in columns:
            if i >= Nfields:
                print("Warning: the index {} is out of bounds with {}, this index is ignored".format(i,Nfields))
            else:
                names.append(self.getName(int(i)))

    else:
        raise ValueError("Argument for columns of wrong type: {}".format(type(columns)))

    return np.atleast_1d(names)

def get_n_selected_rows(self, arg):
    """Check if the argument given contains a rows selection [rows,columns],
    or only column selection [columns] then return the number of selected rows.
    If the argument is a tuple of length 2 and its first element is a valid argument
    for indexing rows, then the function returns the number of selected rows, -1 otherwise."""
    n_sel_rows = -1
    if isinstance(arg, tuple) and len(arg)==2:
        array_test = np.zeros(get_n_rows(self))
        try: # test if first element of tuple is a valid argument for indexing rows. If yes, then we assume it is the argument for rows.
            vals = array_test[arg[0],]
            if (has_one_element(vals)):
                n_sel_rows = 1
            else:
                n_sel_rows = len(vals)
        except IndexError:
            n_sel_rows = -1
    return n_sel_rows

def get_n_rows(self, use_sel=None):
    """ get number of rows of the Db when using or not a selection"""
    if use_sel is None:
        use_sel = self.useSel
    nrows = self.getNSample(use_sel)
    return nrows

def getdbitem(self,arg):
    """
    Extract data from a Db. Use Db[arg]

    Parameters
    ----------
    arg is (rows, columns) or columns
    rows : (optional) int, list of int, or slice. Which rows (samples) to extract.
    columns: str or list of str. Names of the variables to extract.
             int, list of int, or slice. Indices of the variables to extract.
             gstlearn.ELoc. Locator of the variables to extract.

    Returns
    -------
    numpy.ndarray
        1D array for a single series, or 2D array of shape (nrows, nvars) for multiple series/versions.
    """
    nrows = get_n_rows(self)
    n_sel_rows = get_n_selected_rows(self, arg)
    if n_sel_rows >= 0:
        rows = arg[0]
        columns = arg[1]
    else:
        rows = slice(None,None,None) # extract all rows
        columns = arg

    # Extract columns and expand multi-version variables into separate series
    col_names = find_column_names(self, columns)
    series_list = []
    seen_series = set()
    for cname in col_names:
        nver = int(self.getNVersions(cname))
        if nver < 1:
            nver = 1
        if nver > 1:
            for iv in range(nver):
                key = (cname, iv)
                if key not in seen_series:
                    seen_series.add(key)
                    col_id = gl.ColID(cname, iv) if hasattr(gl, "ColID") else cname
                    series_list.append(np.asarray(self.getColumn(col_id, self.useSel), dtype=np.float64))
        else:
            key = (cname, 0)
            if key not in seen_series:
                seen_series.add(key)
                series_list.append(np.asarray(self.getColumn(cname, self.useSel, 0), dtype=np.float64))

    nb_series = len(series_list)
    if nb_series == 0:
        temp = np.empty((nrows, 0), dtype=np.float64)
    else:
        temp = np.column_stack(series_list)

    # Extract rows
    temp = temp[rows,]
    if len(temp.shape) == 2 and temp.shape[1] == 1:
        return temp[:,0]

    return temp

# This function will add a set of columns to a db.
# If some of the names exist, the corresponding variables will be replaced
# and not added.
# If the dimension of 'tab' is a multiple of the number of (active) samples in db,
# several versions are created.

def setdbitem(self, name, tab):
    # Analyze input arguments
    n_sel_rows = get_n_selected_rows(self, name)
    if n_sel_rows >= 0:
        rows = name[0]
        columns = name[1]
    else:
        columns = name

    # Find existing column names
    arr_columns = np.atleast_1d(columns)
    col_names = find_column_names(self, columns)  # Existing names

    # Analyze input table
    if isinstance(tab, (float, np.floating, int, np.integer, bool, np.bool_)):
        nrows = get_n_rows(self)
        nvars = len(col_names)  # Only modify existing columns when given a scalar
        tab = np.ones((nrows, nvars)) * tab
        if n_sel_rows > 0:
            tab = np.atleast_2d(tab[rows, :])
    else:
        tab = np.copy(np.float64(tab))
        if len(tab.shape) == 1:
            tab = np.atleast_2d(tab)
            if n_sel_rows != 1:
                tab = tab.T
        nrows, nvars = tab.shape

    if n_sel_rows == 1:
        tab = np.squeeze(tab, axis=0)

    multiplicity = 1
    nversion = 1
    create_multi_version = False

    # Case 1: Modify existing variables when counts match
    if len(col_names) == nvars and n_sel_rows <= 0:
        use_sel, multiplicity = check_nrows(self, nrows)
        new_names = col_names

    # Case 2: Explicit list/array of names matching nvars
    elif len(arr_columns) == nvars and is_list_type(arr_columns, (str, np.str_)):
        use_sel, multiplicity = (
            check_nrows(self, nrows) if n_sel_rows <= 0 else (self.useSel, 1)
        )
        new_names = list(arr_columns)

    # Case 3: Single name ("data") -> either (nrows, nvars) = (samples, versions)
    # or (multiplicity * samples, 1) with multiplicity > 1
    elif isinstance(columns, (str, np.str_)) and n_sel_rows <= 0:
        use_sel, multiplicity = check_nrows(self, nrows)
        if len(col_names) > 1:
            raise ValueError(
                f"There is more than one variable name corresponding to '{columns}' "
                f"in the Db: {col_names}"
            )
        new_names = [col_names[0]] if len(col_names) == 1 else [str(columns)]
        if multiplicity > 1 and nvars > 1:
            raise NotImplementedError(
                f"Multi-variable (nvars={nvars}) with row multiplicity ({multiplicity}) "
                "is not supported yet."
            )
        if multiplicity > 1:
            nversion = multiplicity
            create_multi_version = True
        elif nvars > 1:
            nversion = nvars
            create_multi_version = True

    else:
        raise ValueError(
            "Wrong type or length of input ({0}): the input should correspond "
            "either to a number of existing variables ({1}) equal to the "
            "number of columns of the table (nvar={2}), or should be a name or "
            "list of names in order to create/update variables.".format(
                columns, len(col_names), nvars
            )
        )

    # Create a single variable with `nversion` versions via addOneColumn
    # Sample index varies first, then version index (see Db::addOneColumn)
    if create_multi_version:
        col_name = new_names[0]
        if len(col_names) == 1:
            self.deleteColumns([col_name])

        if multiplicity > 1:
            # tab has shape (multiplicity * base_len, 1) -> reshape to (base_len, multiplicity)
            base_len = nrows // multiplicity
            tab_versions = tab[:, 0].reshape((base_len, multiplicity), order="F")
        else:
            # tab already has shape (nrows, nversion) -> (samples, versions)
            tab_versions = tab

        vec_tab = np.double(tab_versions).ravel(order="F").tolist()
        self.addOneColumn(
            col_name,
            0.0,
            vec_tab,
            gl.ERole.fromKey("UNDEFINED"),
            0,
            nversion,
            use_sel,
        )
        return

    # Loop over target variable names to modify/create each column
    for i, col_name in enumerate(new_names):
        existing_names = find_column_names(self, col_name)
        if len(existing_names) > 1:
            raise ValueError(
                "There is more than one variable name corresponding to '{}' "
                "in the Db: {}".format(col_name, existing_names)
            )

        if n_sel_rows > 0:
            use_sel = self.useSel
            if len(existing_names) == 0:
                nrows_tot = get_n_rows(self, use_sel)
                tab_i = np.empty(nrows_tot)
                tab_i.fill(np.nan)
            elif len(existing_names) == 1:
                tab_i = self[col_name]

            tab_i = np.squeeze(tab_i)
            if n_sel_rows == 1:
                tab_i[rows, ] = tab[i]
            else:
                tab_i[rows, ] = tab[:, i]

            tab_i[np.isnan(tab_i)] = np.nan
            vect_double = np.double(tab_i)
            self.setColumn(col_name, vect_double.tolist(), use_sel)

        else:
            # Standard single-version column case
            tab_i = np.empty(nrows)
            tab_i[:] = tab[:, i]
            tab_i[np.isnan(tab_i)] = np.nan
            vect_double = np.double(tab_i)
            self.setColumn(col_name, vect_double.tolist(), use_sel)

    return

setattr(gl.Db,"useSel",False)

setattr(gl.Db,"__getitem__",getdbitem)
setattr(gl.Db,"__setitem__",setdbitem)

def Vector_toTL(self):
  return np.array(self)

setattr(gl.VectorDouble, "toTL", Vector_toTL)
setattr(gl.VectorInt, "toTL", Vector_toTL)

def VectorVector_toTL(self):
  retvec = []
  for vec in self:
    retvec.append(np.array(vec))
  return (retvec)

setattr(gl.VectorVectorDouble, "toTL", VectorVector_toTL)

try:
    from .conv import *
except ModuleNotFoundError:
    pass

%}
