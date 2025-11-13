# Sources
VPATH=../src/
I_OBJS=$(call get_objs, ../src/)

default: imeow.a

.SECONDEXPANSION:
imeow.a: $$(I_OBJS)
	@$(call color_echo, Building imeow.a...)
	$(AR) ruv $@ $^
	$(RANLIB) $@
	@echo $(TOPDIR)

clean:
	- /bin/rm -f *.o *.a *.mod

include ../setting.mk
include depend.mk
