module jaxelmPythonMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Fortran interfaces of jaxelm_python.c, which calls jaxelm/coupled.py.
  ! Each function returns 0, or 1 after printing the Python traceback.
  ! Strings end with c_null_char. Arrays by cell have the cell as last index.
  !-----------------------------------------------------------------------

  use iso_c_binding, only : c_int, c_double, c_char

  implicit none
  public

  interface

     integer(c_int) function jaxelm_py_start(python, path) bind(c)
       import
       character(kind=c_char), intent(in) :: python(*), path(*)
     end function jaxelm_py_start

     integer(c_int) function jaxelm_py_init(options, ncell, lat, lon, cells, x2l_names, &
          l2x_names, patches) bind(c)
       import
       character(kind=c_char), intent(in) :: options(*), x2l_names(*), l2x_names(*)
       integer(c_int), value              :: ncell
       real(c_double), intent(in)         :: lat(*), lon(*)
       integer(c_int), intent(in)         :: cells(*)   ! in the global grid, from 1
       integer(c_int), intent(out)        :: patches    ! most patches in a cell
     end function jaxelm_py_init

     ! The surface file, read by E3SM: asked before jaxelm_py_init, and if wanted, every variable
     ! is given before it. The facts are then exchanged between jaxelm_py_init and jaxelm_py_build.

     integer(c_int) function jaxelm_py_wants_surface(options, wants) bind(c)
       import
       character(kind=c_char), intent(in) :: options(*)
       integer(c_int), intent(out)        :: wants      ! 1, or 0 if jaxELM reads the file itself
     end function jaxelm_py_wants_surface

     integer(c_int) function jaxelm_py_give(name, data, n, shape, ndim, type, by_cell) bind(c)
       import
       character(kind=c_char), intent(in) :: name(*)
       real(c_double), intent(in)         :: data(*)    ! cells of this rank last, if by_cell
       integer(c_int), value              :: n, ndim
       integer(c_int), intent(in)         :: shape(*)   ! in the file, in C order, without cells
       integer(c_int), value              :: type       ! in the file: 0 int, 1 real, 2 double
       integer(c_int), value              :: by_cell    ! 1, or 0 for a variable without cells
     end function jaxelm_py_give

     integer(c_int) function jaxelm_py_local_facts(facts, n) bind(c)
       import
       integer(c_int), intent(out) :: facts(*)          ! whole numbers about this rank
       integer(c_int), value       :: n
     end function jaxelm_py_local_facts

     integer(c_int) function jaxelm_py_global_facts(facts, n) bind(c)
       import
       integer(c_int), intent(in) :: facts(*)           ! the largest of each over all ranks
       integer(c_int), value      :: n
     end function jaxelm_py_global_facts

     integer(c_int) function jaxelm_py_build(patches, nrestart, nhistory) bind(c)
       import
       integer(c_int), value       :: patches             ! the most over all ranks
       integer(c_int), intent(out) :: nrestart, nhistory  ! values by cell
     end function jaxelm_py_build

     integer(c_int) function jaxelm_py_get_export(l2x, n) bind(c)
       import
       real(c_double), intent(inout) :: l2x(*)
       integer(c_int), value         :: n
     end function jaxelm_py_get_export

     integer(c_int) function jaxelm_py_step(x2l, nx2l, l2x, nl2x, nstep, ymd, tod, day, &
          next_sw_calday, orbit, supply, nsupply) bind(c)
       import
       real(c_double), intent(in)    :: x2l(*)
       real(c_double), intent(inout) :: l2x(*)
       integer(c_int), value         :: nx2l, nl2x
       integer(c_int), value         :: nstep, ymd, tod, day  ! end of the step
       real(c_double), value         :: next_sw_calday
       real(c_double), intent(in)    :: orbit(4)  ! eccen, obliqr, lambm0, mvelpp
       real(c_double), intent(in)    :: supply(*) ! for the carbon and nutrient cycles
       integer(c_int), value         :: nsupply   ! 0 without them
     end function jaxelm_py_step

     integer(c_int) function jaxelm_py_pack(kind, data, n) bind(c)
       import
       character(kind=c_char), intent(in) :: kind(*)  ! restart, history or patches
       real(c_double), intent(inout)      :: data(*)
       integer(c_int), value              :: n
     end function jaxelm_py_pack

     integer(c_int) function jaxelm_py_load_restart(path, nstep) bind(c)
       import
       character(kind=c_char), intent(in) :: path(*)
       integer(c_int), intent(out)        :: nstep
     end function jaxelm_py_load_restart

     ! The rest is for the first rank, with the data of all ranks.

     integer(c_int) function jaxelm_py_open_history(patches, n, cells, lat, lon, ncell, &
          continues) bind(c)
       import
       real(c_double), intent(in) :: patches(*), lat(*), lon(*)
       integer(c_int), intent(in) :: cells(*)
       integer(c_int), value      :: n, ncell, continues
     end function jaxelm_py_open_history

     integer(c_int) function jaxelm_py_add_history(data, n, nstep, ymd, tod, day) bind(c)
       import
       real(c_double), intent(in) :: data(*)
       integer(c_int), value      :: n, nstep, ymd, tod, day
     end function jaxelm_py_add_history

     integer(c_int) function jaxelm_py_save_restart(path, data, n, nstep) bind(c)
       import
       character(kind=c_char), intent(in) :: path(*)
       real(c_double), intent(in)         :: data(*)
       integer(c_int), value              :: n, nstep
     end function jaxelm_py_save_restart

     integer(c_int) function jaxelm_py_finish() bind(c)
       import
     end function jaxelm_py_finish

  end interface

end module jaxelmPythonMod
