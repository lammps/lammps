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

#ifndef LMP_VARIABLE_H
#define LMP_VARIABLE_H

#include "pointers.h"
#include "safe_pointers.h"

namespace LAMMPS_NS {
class Region;

class Variable : protected Pointers {

 public:
  Variable(class LAMMPS *);
  ~Variable() override;
  void set(int, char **);
  void set(const std::string &);
  void set(char *, int, char **);
  int set_string(const char *, const char *);
  int next(int, char **);

  int find(const char *);
  void set_arrays(int);
  void python_command(int, char **);
  void purge_atomfile();
  void clear_in_progress();

  [[nodiscard]] int get_nvar() const { return (int) variables.size(); }
  [[nodiscard]] const char *get_name(int i) const;
  [[nodiscard]] const char *get_style(int i) const;
  [[nodiscard]] std::string get_info(int i) const;

  int equalstyle(int);
  int atomstyle(int);
  int vectorstyle(int);
  char *pythonstyle(char *, char *);
  int internalstyle(int);

  char *retrieve(const char *);
  double compute_equal(int);
  double compute_equal(const std::string &);
  virtual void compute_atom(int, int, double *, int, int);
  int compute_vector(int, double **);
  void internal_set(int, double);
  int internal_create(char *, double);

  tagint int_between_brackets(char *&, int);
  double evaluate_boolean(char *);

  static constexpr int VALUELENGTH = 64;

 protected:
  struct VecVar {
    int n, nmax;
    int dynamic;
    bigint currentstep;
    double *values;
  };

  struct VarInfo {
    std::string name;
    int style;
    int num;
    int which;
    int pad;
    int pyindex;
    int eval_in_progress;
    class VarReader *reader;
    char **data;
    double dvalue;
    VecVar vec;

    VarInfo();
    VarInfo(const VarInfo &) = delete;
    ~VarInfo();

    VarInfo(VarInfo &&) noexcept;
    VarInfo &operator=(VarInfo &&) noexcept;
    void clear();
  };
  std::vector<VarInfo> variables;

  struct Tree {              // parse tree for atom-style or vector-style vars
    double value;            // single scalar
    double *array;           // per-atom or per-type list of doubles
    int *iarray;             // per-atom list of ints
    bigint *barray;          // per-atom list of bigints
    int type;                // operation, see enum{} in variable.cpp
    int nvector;             // length of array for vector-style variable
    int nstride;             // stride between atoms if array is a 2d array
    int selfalloc;           // 1 if array is allocated here, else 0
    int ivalue;              // extra value needed for gmask, grmask
    int nextra;              // # of additional args beyond first 2
    Region *region;          // region pointer for rmask, grmask
    Tree *first, *second;    // ptrs further down tree for first 2 args
    Tree **extra;            // ptrs further down tree for nextra args

    int pyvar;       // index of Python variable invoked as py_name()
    int argcount;    // # of args to associated Python function
    int *argvars;    // indices of internal variables for each arg

    Tree() :
        value(0.0), array(nullptr), iarray(nullptr), barray(nullptr), type(0), nvector(0),
        nstride(0), selfalloc(0), ivalue(0), nextra(0), region(nullptr), first(nullptr),
        second(nullptr), extra(nullptr), pyvar(-1), argcount(0), argvars(nullptr)
    {
    }
  };

  // seams for accelerator packages that keep a second copy of the per-atom
  // data.  each of these reads per-atom arrays on the host, so VariableKokkos
  // overrides them to make the data it needs current and then delegates here.

  virtual void atom_vector(char *, Tree **, Tree **, int &);
  static int is_group_function(const char *);
  virtual int group_function(char *, char *, Tree **, Tree **, int &, double *, int &, int);
  static int is_special_function(const std::string &);
  virtual int special_function(const std::string &, char *, Tree **, Tree **, int &, double *,
                               int &, int, char *, int &, char *&);
  virtual void peratom2global(int, char *, double *, int, tagint, Tree **, Tree **, int &,
                              double *, int &);
  virtual void custom2global(int *, double *, int, tagint, Tree **, Tree **, int &, double *,
                             int &);

  // per-atom data reached through a compute or fix cannot be identified from
  // the formula, so evaluate() passes a null pointer and asks for all of it.
  // custom properties pass the i_ / d_ / i2_ / d2_ name they were given.

  virtual void sync_peratom(const char *) {}

 private:
  int treetype;    // ATOM or VECTOR flag for formula evaluation

  class RanMars *randomequal;    // random number generator for equal-style vars
  class RanMars *randomatom;     // random number generator for atom-style vars

  int precedence[18];    // precedence level of math operators
                         // set length to include up to XOR in enum

  int compute_python(int);
  void remove(int);
  int recycle();

  void copy(int, char **, char **);
  double evaluate(char *, Tree **, int);
  double collapse_tree(Tree *);
  double eval_tree(Tree *, int);
  int size_tree_vector(Tree *);
  int compare_tree_vector(int, int);
  void free_tree(Tree *);
  int find_matching_paren(char *, int, char *&, int);
  int math_function(char *, char *, Tree **, Tree **, int &, double *, int &, int);
  Region *region_function(char *, int);
  int feature_function(char *, char *, Tree **, Tree **, int &, double *, int &, int);
  int is_atom_vector(char *);
  int parse_args(char *, char **);
  void parse_vector(int, char *);
  char *find_next_comma(char *);
  void print_var_error(const std::string &, int, const std::string &, int, int global = 1);
  void print_tree(Tree *, int);
};

class VarReader : protected Pointers {
 public:
  class FixStoreAtom *fixstore;
  char *id_fix;

  VarReader(class LAMMPS *, char *, char *, int);
  ~VarReader() override;
  int read_scalar(char *);
  int read_peratom();

 private:
  int me, style;
  SafeFilePtr fp;
  char *buffer;
};

}    // namespace LAMMPS_NS

#endif
