AC_INIT([RASPA],[2.0])
AC_CONFIG_SRCDIR([src/main.c])
AC_CONFIG_MACRO_DIR([m4])
AM_INIT_AUTOMAKE

dnl Checks for programs.
AC_PROG_CC
dnl The sources need C99. Autoconf 2.70 and later select C11/C99 in AC_PROG_CC,
dnl older versions need AC_PROG_CC_C99 (e.g. the Intel compiler defaults to C89).
m4_version_prereq([2.70],[],[AC_PROG_CC_C99])
AC_MSG_CHECKING([whether $CC accepts C99 code])
AC_COMPILE_IFELSE([AC_LANG_PROGRAM([[]],[[int sum=0; for(int i=0;i<4;i++) sum+=i; return sum==6?0:1;]])],
  [AC_MSG_RESULT([yes])],
  [AC_MSG_RESULT([no])
   AC_MSG_ERROR([the C compiler does not accept C99 code; add the option to CFLAGS, e.g. CFLAGS="-std=c99 -O2"])])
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
