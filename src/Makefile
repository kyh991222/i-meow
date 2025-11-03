default: imeow.a

.SECONDEXPANSION:
imeow.a: $$(I_OBJS)
	@$(call color_echo, Building imeow.a...)
	$(AR) ruv $@ $^
	$(RANLIB) $@

include ../mods.mk