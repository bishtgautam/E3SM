/*
 * Runs jELM's Python inside E3SM: starts an interpreter and calls the entry points
 * of jelm/coupled.py. Used only through jelmPythonMod.F90.
 *
 * Arrays are passed without copying, as memory views. Every function returns 0, or 1
 * after printing the Python traceback to stderr; the caller then aborts the model.
 */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <fenv.h>

static PyObject *module = NULL;

/* The interpreter lock is held only during a call, so that JAX's threads can run.
 * JAX also divides by zero on purpose, which E3SM's debug builds would trap. */
typedef struct { PyGILState_STATE gil; fenv_t fpe; } guard_t;

static guard_t enter(void) {
  guard_t g;
  feholdexcept(&g.fpe);
  g.gil = PyGILState_Ensure();
  return g;
}

/* Ends a call. Consumes result; NULL means that Python raised an exception. */
static int leave(guard_t g, PyObject *result) {
  int failed = (result == NULL);
  if (failed) PyErr_Print();
  Py_XDECREF(result);
  PyGILState_Release(g.gil);
  fesetenv(&g.fpe);
  return failed;
}

static PyObject *in(const void *data, size_t size, long n) {
  return PyMemoryView_FromMemory((char *)data, (Py_ssize_t)(size * n), PyBUF_READ);
}

static PyObject *out(double *data, long n) {
  return PyMemoryView_FromMemory((char *)data, (Py_ssize_t)(sizeof(double) * n), PyBUF_WRITE);
}

/* python: the interpreter whose packages are used, such as that of a virtual
 * environment. path: the folder that holds the jelm package. */
int jelm_py_start(const char *python, const char *path) {
  PyConfig config;
  PyStatus status;
  int failed = 1;

  PyConfig_InitPythonConfig(&config);
  config.install_signal_handlers = 0;
  config.parse_argv = 0;
  config.write_bytecode = 0; /* several ranks share the source folder */
  status = PyConfig_SetBytesString(&config, &config.program_name, python);
  if (!PyStatus_Exception(status))
    status = PyConfig_SetBytesString(&config, &config.executable, python);
  if (!PyStatus_Exception(status)) status = Py_InitializeFromConfig(&config);
  PyConfig_Clear(&config);
  if (PyStatus_Exception(status)) {
    fprintf(stderr, "jELM: Python did not start: %s\n", status.err_msg ? status.err_msg : "");
    return 1;
  }

  fenv_t fpe;
  feholdexcept(&fpe);
  PyObject *folders = PySys_GetObject("path"); /* borrowed */
  PyObject *folder = PyUnicode_DecodeFSDefault(path);
  if (folders && folder && PyList_Insert(folders, 0, folder) == 0) {
    module = PyImport_ImportModule("jelm.coupled");
    failed = (module == NULL);
  }
  Py_XDECREF(folder);
  if (failed) PyErr_Print();
  PyEval_SaveThread();
  fesetenv(&fpe);
  return failed;
}

int jelm_py_init(const char *options, int ncell, const double *lat, const double *lon,
                 const int *cells, const char *x2l_names, const char *l2x_names, int *patches) {
  guard_t g = enter();
  PyObject *r = PyObject_CallMethod(module, "init", "sNNNss", options, in(lat, 8, ncell),
                                    in(lon, 8, ncell), in(cells, sizeof(int), ncell),
                                    x2l_names, l2x_names);
  if (r) *patches = (int)PyLong_AsLong(r);
  return leave(g, r);
}

int jelm_py_build(int patches, int *nrestart, int *nhistory) {
  guard_t g = enter();
  PyObject *r = PyObject_CallMethod(module, "build", "i", patches);
  if (r && !PyArg_ParseTuple(r, "ii", nrestart, nhistory)) Py_CLEAR(r);
  return leave(g, r);
}

int jelm_py_get_export(double *l2x, int n) {
  guard_t g = enter();
  return leave(g, PyObject_CallMethod(module, "get_export", "N", out(l2x, n)));
}

int jelm_py_step(const double *x2l, int nx2l, double *l2x, int nl2x, int nstep, int ymd, int tod,
                 int day, double next_sw_calday, const double *orbit, const double *supply,
                 int nsupply) {
  guard_t g = enter();
  PyObject *more = nsupply > 0 ? in(supply, 8, nsupply) : Py_NewRef(Py_None);
  return leave(g, PyObject_CallMethod(module, "step", "NNiiiidddddN", in(x2l, 8, nx2l),
                                      out(l2x, nl2x), nstep, ymd, tod, day, next_sw_calday,
                                      orbit[0], orbit[1], orbit[2], orbit[3], more));
}

int jelm_py_pack(const char *kind, double *data, int n) {
  guard_t g = enter();
  return leave(g, PyObject_CallMethod(module, "pack", "sN", kind, out(data, n)));
}

int jelm_py_load_restart(const char *path, int *nstep) {
  guard_t g = enter();
  PyObject *r = PyObject_CallMethod(module, "load_restart", "s", path);
  if (r) *nstep = (int)PyLong_AsLong(r);
  return leave(g, r);
}

int jelm_py_open_history(const double *patches, int n, const int *cells, const double *lat,
                         const double *lon, int ncell, int continues) {
  guard_t g = enter();
  PyObject *r = PyObject_CallMethod(module, "open_history", "NNNN", in(patches, 8, n),
                                    in(cells, sizeof(int), ncell), in(lat, 8, ncell),
                                    in(lon, 8, ncell));
  if (r && continues) {
    Py_DECREF(r);
    r = PyObject_CallMethod(module, "continue_history", NULL);
  }
  return leave(g, r);
}

int jelm_py_add_history(const double *data, int n, int nstep, int ymd, int tod, int day) {
  guard_t g = enter();
  return leave(g, PyObject_CallMethod(module, "add_history", "Niiii", in(data, 8, n), nstep, ymd,
                                      tod, day));
}

int jelm_py_save_restart(const char *path, const double *data, int n, int nstep) {
  guard_t g = enter();
  return leave(g, PyObject_CallMethod(module, "save_restart", "sNi", path, in(data, 8, n), nstep));
}

/* The interpreter is left running: JAX's threads do not survive its end. */
int jelm_py_finish(void) {
  guard_t g = enter();
  return leave(g, PyObject_CallMethod(module, "finish", NULL));
}
