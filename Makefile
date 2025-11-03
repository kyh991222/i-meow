##############################
# Edit mods.mk for flags
##############################

default: all
all: depend imeow.a
	@$(call color_echo, Building all...)
imeow.a:
	- ( cd build;$(MAKE) -j8 )
depend:
	- ( cd build;makedepf90 ../src/*.f90 -b='' >depend.mk )
clean:
	- ( cd build;$(MAKE) clean )
	- ( cd src;rm -f *.i90 *.o *.mod )
