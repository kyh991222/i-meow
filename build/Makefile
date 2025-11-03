VPATH=../src/

default: imeow.a

.SECONDEXPANSION:
imeow.a: $$(I_OBJS)
	@$(call color_echo, Building imeow.a...)
	$(AR) ruv $@ $^
	$(RANLIB) $@

clean:
	- /bin/rm -f *.o *.a *.mod

include ../mods.mk
