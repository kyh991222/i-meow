# QE Path
QE_DIR=../ # relative path to QE root directory
PRJDIR=$(abspath $(dir $(filter %setting.mk,$(MAKEFILE_LIST)))/$(QE_DIR))
include $(PRJDIR)/make.inc

# FLAGS
DFLAGS+=
FFLAGS+=
LDFLAGS+=

# Modules
QE_DEPS= pwlibs
MODFLAGS= \
	$(BASEMOD_FLAGS) \
	$(MOD_FLAG)$(TOPDIR)/PW/src \
	$(MOD_FLAG)$(TOPDIR)/PP/src \
	$(MOD_FLAG)$(TOPDIR)/dft-d3
QE_MODS=\
	$(TOPDIR)/PP/src/libpp.a \
	$(TOPDIR)/PW/src/libpw.a \
	$(TOPDIR)/KS_Solvers/libks_solvers.a \
	$(TOPDIR)/dft-d3/libdftd3qe.a \
	$(BASEMODS)
qedeps:
	if test -n "$(QE_DEPS)" ; then \
	( cd $(TOPDIR) && $(MAKE) $(QE_DEPS) || exit 1 ) ; fi


# Functions
KGRN := \033[0;32m
KNRM := \033[0m
define color_echo
	@echo -e "${KGRN}$(1)${KNRM}"
endef

# Parse Source Files
SRC_EXT := f90
define get_objs
	$(foreach ext,$(SRC_EXT), \
		$(patsubst %.f90,%.o, \
			$(notdir $(wildcard ${1}*.$(ext)))))
endef
