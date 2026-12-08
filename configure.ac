AC_INIT([RASPA],[2.0])
AC_CONFIG_SRCDIR([src/main.c])
AC_CONFIG_MACRO_DIR([m4])
AM_INIT_AUTOMAKE

dnl Checks for programs.
AC_PROG_CC
LT_INIT

dnl Checks for header files.
AC_CHECK_HEADERS([math.h string.h])

dnl Checks for optional libraries.
AC_SEARCH_LIBS([ddot_],[blas])
AC_SEARCH_LIBS([dsyevd_],[lapack],
  [AC_DEFINE([HAVE_LAPACK],[1],[Define if you have LAPACK library.])])

dnl FFTW is used only when both the header and the library are found.
AC_CHECK_HEADERS([fftw3.h],
  [AC_SEARCH_LIBS([fftw_plan_dft_r2c_1d],[fftw3],
    [AC_DEFINE([HAVE_FFTW3],[1],[Define if you have FFTW library.])])])

AC_CONFIG_FILES([Makefile
src/Makefile
forcefield/Makefile
forcefield/ExampleMOFsForceField/Makefile
forcefield/ExampleZeolitesForceField/Makefile
forcefield/ExampleMoleculeForceField/Makefile
forcefield/Dubbeldam2007FlexibleIRMOF-1/Makefile
forcefield/Dubbeldam2007FlexibleIRMOF-10/Makefile
forcefield/Dubbeldam2007FlexibleIRMOF-16/Makefile
forcefield/CoreShellSchroderSauer/Makefile
forcefield/Nicholas/Makefile
molecules/Makefile
molecules/ExampleDefinitions/Makefile
framework/Makefile
framework/Dubbeldam2007FlexibleIRMOF-1/Makefile
framework/Dubbeldam2007FlexibleIRMOF-10/Makefile
framework/Dubbeldam2007FlexibleIRMOF-16/Makefile
framework/CoreShellSchroderSauer/Makefile
framework/Demontis/Makefile
framework/DemontisModified/Makefile
framework/Nicholas/Makefile
framework/NicholasModified/Makefile
structures/Makefile
structures/zeolites/Makefile
structures/mofs/Makefile
structures/minerals/Makefile
structures/ceramics/Makefile
structures/zeolites/cif/Makefile
structures/zeolites/block/Makefile
structures/zeolites/ions/Makefile
structures/mofs/cif/Makefile
structures/mofs/block/Makefile
structures/mofs/ions/Makefile
structures/minerals/cif/Makefile
structures/ceramics/cif/Makefile
])
AC_OUTPUT
