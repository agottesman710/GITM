#  Vendored BATL (Block Adaptive Tree Library) for GITM: libUABATL.a
#  Source: upstream SWMFsoftware/srcBATL, see UPSTREAM_VERSION and update_batl.sh.
#  Module names are renamed BATL_* -> UABATL_*; file names are unchanged.

SHELL = /bin/sh

include ../Makefile.def
include ../Makefile.conf
-include Makefile.DEPEND

OBJECTS = \
	BATL_amr.o \
	BATL_amr_criteria.o \
	BATL_geometry.o \
	BATL_grid.o \
	BATL_high_order.o \
	BATL_interpolate_amr.o \
	BATL_lib.o \
	BATL_mpi.o \
	BATL_particles.o \
	BATL_pass_cell.o \
	BATL_pass_cell_gpu_parallel.o \
	BATL_pass_face.o \
	BATL_pass_face_field.o \
	BATL_pass_node.o \
	BATL_region.o \
	BATL_size.o \
	BATL_test.o \
	BATL_tree.o

MYLIB = ${LIBDIR}/libUABATL.a

# BATL_size.f90 is written by GITM's Config.pl -g=... (nI=nAlts, nJ=nLons, nK=nLats)
BATL_size.f90:
	cp -f BATL_size_orig.f90 BATL_size.f90

DEPEND: BATL_size.f90
	@perl ${SCRIPTDIR}/depend.pl ${SEARCH} ${OBJECTS}

LIB:	DEPEND
	@make --no-print-directory ${MYLIB}
	@echo

${MYLIB}: ${OBJECTS}
	rm -f ${MYLIB}
	${AR} ${MYLIB} ${OBJECTS}

# 'clean' comes from Makefile.conf (removes *.o *.mod *.a)

distclean: clean
	rm -f BATL_size.f90 Makefile.DEPEND
