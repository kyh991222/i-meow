##############################
# Edit setting.mk for more flags
##############################
# Build target
define build
	cd build;	$(MAKE) $@
endef

default: all

all: depend qedeps imeow.a

imeow.a:
	@$(call build)

depend:
	- ( cd build; \
	if command -v makedepf90 >/dev/null 2>&1; then \
	  makedepf90 ../src/*.f90 -nosrc -b='' >depend.mk ; \
	fi )

qedeps:
	@$(call build)
clean:
	@$(call build)
	- ( cd src && /bin/rm -f *.i90 *.o *.mod )

