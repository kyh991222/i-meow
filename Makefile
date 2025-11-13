##############################
# Edit setting.mk for more flags
##############################
# Build target
define build
	cd build;	$(MAKE) -j8 $@
endef

default: all

all: depend qedeps imeow.a

imeow.a:
	@$(call build)

depend:
	- ( cd build;makedepf90 ../src/*.f90 -b='' >depend.mk )

qedeps:
	@$(call build)
clean:
	@$(call build)
	- ( cd src;rm -f *.i90 *.o *.mod )

