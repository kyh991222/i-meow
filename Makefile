##############################
# Edit mods.mk for flags
##############################

default: all
all: depend imeow.a
	@$(call color_echo, Building all...)
imeow.a:
	- ( cd src;$(MAKE) -j8 )
depend:
	- ( cd src;makedepf90 *.f90 >depend.mk )
clean:
	- ( cd src;$(MAKE) clean )
