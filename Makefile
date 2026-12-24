# erfasm
#   make          build a drop-in liberfa: build/<cpu>/liberfa.a, and the shared library in build/<cpu>/shared/
#   make test     check it: against the original C, ERFA's own tests, and bit for bit against other CPUs
#   make bench    time it against the original C, with warm and with cold caches
#   make method   how much of the speed is the method and how much the assembly
#   make truth    check it against 50-digit arithmetic   (Python with mpmath)
#   make tables   rebuild src/tables from ERFA's source  (Python with numpy and mpmath)
# On an Apple silicon Mac, ARCH=x86_64 builds and tests the Intel version under Rosetta.
OS     := $(shell uname -s)
ARCH   ?= $(shell uname -m)
ifeq ($(origin CC),default)
CC      = $(if $(filter Darwin,$(OS)),/usr/bin/clang,cc)
endif
CFLAGS ?= -O2
PYTHON ?= python3
B       = build/$(ARCH)
E       = vendor/erfa/src
DEFS    = -DPACKAGE_VERSION='"2.0.1"' -DPACKAGE_VERSION_MAJOR=2 -DPACKAGE_VERSION_MINOR=0 -DPACKAGE_VERSION_MICRO=1 -DSOFA_VERSION='"20231011"'
MAC     = $(filter Darwin,$(OS))
AF      = $(if $(MAC),-arch $(ARCH))
SO      = $(if $(MAC),dylib,so)
comma  := ,

# The functions with assembly kernels.  Their original C is compiled under the name eraXxx_c.
FAST    = nut00a nut00b nut80 xy06 s06 s00 epv00 dtdb
CAPS    = $(shell printf '%s' $(1) | awk '{print toupper(substr($$0,1,1)) substr($$0,2)}')
PLAIN   = $(filter-out t_erfa_c t_erfa_c_extra $(FAST),$(basename $(notdir $(wildcard $(E)/*.c))))
ifneq ($(filter arm64 aarch64,$(ARCH)),)
KERNELS = kernels_fcma kernels_neon tables
SETS    = fcma neon
else ifneq ($(filter x86_64 amd64,$(ARCH)),)
KERNELS = kernels_avx2 tables
SETS    = avx2
DEFS   += -DERFASM_X86
endif
OBJ     = $(PLAIN:%=$(B)/c/%.o) $(FAST:%=$(B)/orig/%.o) $(KERNELS:%=$(B)/%.o) $(B)/api.o
ENV     = $(if $(MAC),$(if $(filter x86_64,$(ARCH)),ROSETTA_ADVERTISE_AVX=1))

all: $(B)/liberfa.a $(B)/shared/liberfa.$(SO)
$(B)/liberfa.a: $(OBJ)
	@ar rcs $@ $^ && echo built $@
$(B)/shared/liberfa.$(SO): $(OBJ)
	@$(CC) $(AF) -shared -o $@ $^ -lm $(if $(MAC),-Wl$(comma)-install_name$(comma)@rpath/liberfa.dylib) && echo built $@
$(B)/c/%.o: $(E)/%.c | dirs
	@$(CC) $(AF) $(CFLAGS) -fPIC $(DEFS) -c $< -o $@
$(B)/orig/%.o: $(E)/%.c | dirs
	@$(CC) $(AF) $(CFLAGS) -fPIC $(DEFS) -Dera$(call CAPS,$*)=era$(call CAPS,$*)_c -c $< -o $@
$(B)/api.o: src/api.c src/erfasm.h | dirs
	@$(CC) $(AF) $(CFLAGS) -Wall -Wextra -fPIC $(DEFS) -I$(E) -c $< -o $@
$(B)/tables.o: src/tables.S src/asm.h $(wildcard src/tables/*) | dirs
	@$(CC) $(AF) -c $< -o $@
$(B)/%.o: src/arm64/%.S src/arm64/kernels.inc.S src/asm.h src/tables/sizes.h | dirs
	@$(CC) $(AF) -c $< -o $@
$(B)/%.o: src/x86_64/%.S src/asm.h src/tables/sizes.h | dirs
	@$(CC) $(AF) -c $< -o $@
dirs:
	@mkdir -p $(B)/c $(B)/orig $(B)/shared

LINK    = $(CC) $(AF) $(DEFS) -I$(E) $< $(B)/liberfa.a -lm -o $@
$(B)/%: test/%.c $(B)/liberfa.a
	@$(LINK) -O2
$(B)/%: bench/%.c $(B)/liberfa.a
	@$(LINK) -O2
$(B)/t_%: $(E)/t_%.c $(B)/liberfa.a
	@$(LINK) -O2
$(B)/robust: test/robust.c test/abi.S $(B)/liberfa.a
	@$(CC) $(AF) $(DEFS) -I$(E) test/robust.c test/abi.S $(B)/liberfa.a -lm -lpthread -o $@ -O2
$(B)/method_in_c: bench/method_in_c.c $(B)/liberfa.a
	@$(LINK) -O3 $(if $(filter arm64 aarch64,$(ARCH)),-mcpu=native,-march=native)

test: $(B)/compare $(B)/bits $(B)/robust $(B)/t_erfa_c $(B)/t_erfa_c_extra
	@$(ENV) sh test/run.sh $(B) $(SETS)
bench: $(B)/bench $(B)/cold
	@$(ENV) $(B)/bench; echo; $(ENV) $(B)/cold
method: $(B)/method_in_c
	@$(ENV) $(B)/method_in_c
truth: $(B)/shared/liberfa.$(SO)
	@$(PYTHON) tools/check_truth.py $(B)/shared/liberfa.$(SO)
tables:
	@$(PYTHON) tools/gen_tables.py
clean:
	rm -rf build
.PHONY: all dirs test bench method truth tables clean
.SECONDARY:
