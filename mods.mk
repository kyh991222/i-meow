QE_DIR=../ # relative path to QE root directory
PRJDIR=$(abspath $(dir $(filter %mods.mk,$(MAKEFILE_LIST)))/$(QE_DIR))
include $(PRJDIR)/make.inc

# Compiler and linker flags
DFLAGS+=
FFLAGS+=
LDFLAGS+=

# Module flags and dependencies
MODFLAGS= \
	$(BASEMOD_FLAGS) \
	$(MOD_FLAG)$(TOPDIR)/PW/src \
	$(MOD_FLAG)$(TOPDIR)/dft-d3
QE_MODS=\
	$(TOPDIR)/PP/src/libpp.a \
	$(TOPDIR)/PW/src/libpw.a \
	$(TOPDIR)/KS_Solvers/libks_solvers.a \
	$(TOPDIR)/dft-d3/libdftd3qe.a \
	$(BASEMODS)
QE_DEPS= pwlibs

# Functions
KGRN := \033[0;32m
KNRM := \033[0m
define color_echo
	@echo -e "${KGRN}$(1)${KNRM}"
endef

SRC_EXT := f90
define get_objs
	$(foreach ext,$(SRC_EXT), \
		$(patsubst %.f90,%.o, \
			$(notdir $(wildcard ${1}/*.$(ext)))))
endef
I_OBJS=$(call get_objs, ../src/)

include depend.mk
