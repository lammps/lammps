/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

#ifndef LMP_PYTHON_UTILS_H
#define LMP_PYTHON_UTILS_H

#include <Python.h>

#include <cstdio>
#include <string>

namespace LAMMPS_NS::PyUtils {

  class GIL {
    PyGILState_STATE gstate;

   public:
    GIL() : gstate(PyGILState_Ensure()) {}
    ~GIL() { PyGILState_Release(gstate); }
  };

  static void Print_Errors()
  {
    PyErr_Print();
    PyErr_Clear();
  }

#ifndef Py_LIMITED_API

  static int Run_SimpleString(const char *cmd)
  {
    return PyRun_SimpleString(cmd);
  }

  static int Run_SimpleFile(FILE *fp, const char *fname)
  {
    return PyRun_SimpleFile(fp, fname);
  }

#else

  // The PyRun_Simple*() functions are not part of the limited C API
  // (and PyRun_SimpleFile() would pass a FILE pointer across the C
  // runtime boundary, which is unsafe on Windows). These replacements
  // only use stable ABI functions and mimic their behavior: run the
  // code in the namespace of the __main__ module, print any Python
  // exception and return 0 on success or -1 on failure.

  static int Run_Code(const char *code, const char *fname)
  {
    PyObject *pModule = PyImport_AddModule("__main__");    // borrowed reference
    if (!pModule) {
      Print_Errors();
      return -1;
    }
    PyObject *pGlobals = PyModule_GetDict(pModule);    // borrowed reference

    PyObject *pCode = Py_CompileString(code, fname, Py_file_input);
    if (!pCode) {
      Print_Errors();
      return -1;
    }

    PyObject *pResult = PyEval_EvalCode(pCode, pGlobals, pGlobals);
    Py_DECREF(pCode);
    if (!pResult) {
      Print_Errors();
      return -1;
    }
    Py_DECREF(pResult);
    return 0;
  }

  static int Run_SimpleString(const char *cmd)
  {
    return Run_Code(cmd, "<string>");
  }

  static int Run_SimpleFile(FILE *fp, const char *fname)
  {
    std::string code;
    char buf[4096];
    size_t n;
    while ((n = fread(buf, 1, sizeof(buf), fp)) > 0) code.append(buf, n);
    if (ferror(fp)) return -1;

    // like PyRun_SimpleFile(), set __file__ while the file is executed
    PyObject *pGlobals = PyModule_GetDict(PyImport_AddModule("__main__"));
    bool set_file = false;
    if ((pGlobals != nullptr) && (PyDict_GetItemString(pGlobals, "__file__") == nullptr)) {
      PyObject *pName = PyUnicode_DecodeFSDefault(fname);
      if ((pName != nullptr) && (PyDict_SetItemString(pGlobals, "__file__", pName) == 0))
        set_file = true;
      Py_XDECREF(pName);
      PyErr_Clear();
    }

    int err = Run_Code(code.c_str(), fname);

    if (set_file && (PyDict_DelItemString(pGlobals, "__file__") != 0)) PyErr_Clear();
    return err;
  }

#endif

} // namespace LAMMPS_NS::PyUtils


#endif
