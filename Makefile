## build the active sibling against a core checkout at the pin.
##
## Written by Aaron Girard, Center for Wave Phenomena,
## Colorado School of Mines, December 2026.
##
## Copyright 2026 The gabbro authors
##
## SPDX-License-Identifier: Apache-2.0
## SPDX-FileCopyrightText: 2026 The gabbro authors
## Provenance: original work.

## ADR 0014: the core is the tooling's single home, and this build is
## a consumer of it. CORE points at a checkout of the core repo at
## the pin meta/CORE_PIN names, one line: the tag, a space, and the
## full sha the tag resolves to (ci checks the sha out into
## build-core/ and make core-pin holds the tag to it; locally point
## CORE at your integration checkout). the sibling compiles the core's
## libgb and cli layer from that checkout, its own generated registry
## (src/cli/tools.c, from the core's codegen with --root), its shared
## table reader (src/cli/table.c) and its tools, the passive
## sibling's Makefile being the pattern.
##
## usage:
##     make CORE=<core checkout>       build (default CORE=build-core;
##                                     a changed CORE needs make clean
##                                     first, the .d files name the old)
##     make gen                        regenerate the registry
##     make check                      registry current, per the core gate
##     make core-pin                   CORE is at the pin's sha, and the
##                                     pin's tag resolves to it there
##     make test                       build, then every tests/test_*.py
##                                     (a CORE off the pin is warned about)
##     make core-tools                 build the core's own tools too,
##                                     linked into $(BUILD) for examples
##     make examples                   run every tool.toml example
##     make exampleflows               run every flow under examples/
##                                     through the core's gate
##     make clean

CC     ?= cc
PYTHON ?= python3
CORE   ?= build-core
BUILD  ?= build
WERROR ?=

## a CORE that is not a core checkout fails here by name, before the
## sed below would print its own errors; make clean and make core-pin
## need no build.
ifeq (,$(filter clean core-pin,$(MAKECMDGOALS)))
ifeq (,$(wildcard $(CORE)/meta/project.toml))
$(error set CORE=<core checkout>: '$(CORE)' holds no meta/project.toml; check out the core at the pin meta/CORE_PIN names (README.md, Building))
endif
endif

WARN  = -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wstrict-prototypes
OPT  ?= -O2 -g
CSTD  = -std=c99

ifeq ($(WERROR),1)
WARN += -Werror
endif

CPPFLAGS += -I$(CORE)/src/libgb/include -I$(CORE)/src/libgb \
            -I$(CORE)/third_party -I$(CORE)/src/cli -Isrc/cli \
            -D_FILE_OFFSET_BITS=64
CPPFLAGS += -MMD -MP
ifeq ($(shell uname -s),Darwin)
CPPFLAGS += -D_DARWIN_C_SOURCE
else
CPPFLAGS += -D_XOPEN_SOURCE=700
endif

CFLAGS += $(CSTD) $(OPT) $(WARN)
LDLIBS += -lm

## openmp when the compiler has it (gcc; clang with libomp), the
## core's probe: the tomography tools run their sources in parallel,
## the same bytes at any thread count. code guards its pragmas with
## #ifdef _OPENMP, so without it the same code runs on one thread.
## OPENMP=n turns it off.
##
## apple's clang refuses -fopenmp, and compiles the same pragmas under
## -Xpreprocessor -fopenmp against homebrew's libomp (brew install
## libomp). so on a mac, when the plain flag fails, the probe looks for
## libomp where `brew --prefix libomp` says when brew is on PATH, then
## in /opt/homebrew/opt/libomp and /usr/local/opt/libomp, brew or not
## (LIBOMP=<dir> names the one place to look, LIBOMP= none), and takes
## the first a program compiles and links against, since brew names
## the place whether or not anything is installed there. its headers
## are read as system headers: omp.h does not pass -Wpedantic in c99.
## a mac without libomp builds on one thread, as before.
##
## the build says in one line, once, whether openmp is on. a build tree
## is one or the other, and a change of flags compiles nothing again:
## make clean before changing (after brew install libomp too). a tree
## built with libomp needs it at run time.
OMP_CFLAGS := -fopenmp
OMP_LDLIBS := -fopenmp
OMP_SAYS   := off (OPENMP=$(OPENMP))
ifneq ($(filter undefined,$(origin OPENMP))$(filter y,$(OPENMP)),)
OMP_ASKED := $(filter y,$(OPENMP))
OMP_HAVE  := $(shell $(CC) -fopenmp -x c -c /dev/null -o /dev/null 2>/dev/null && echo y)
OMP_SAYS  := on ($(CC) -fopenmp)
ifneq ($(OMP_HAVE),y)
OMP_SAYS := off, the tools run on one thread ($(CC) has no -fopenmp)
ifeq ($(shell uname -s),Darwin)
ifeq ($(origin LIBOMP),undefined)
OMP_BREW := $(shell command -v brew >/dev/null 2>&1 && brew --prefix libomp 2>/dev/null)
OMP_LOOK := $(OMP_BREW) $(filter-out $(OMP_BREW),/opt/homebrew/opt/libomp /usr/local/opt/libomp)
else
OMP_LOOK := $(LIBOMP)
endif
OMP_DIR  := $(shell for d in $(OMP_LOOK); do \
    [ -f "$$d/include/omp.h" ] || continue; \
    t=$$(mktemp -d 2>/dev/null) || break; \
    printf '\043include <omp.h>\nint main(void) { return omp_get_max_threads() > 0 ? 0 : 1; }\n' \
    | $(CC) -Xpreprocessor -fopenmp -isystem "$$d/include" -x c - \
          -L"$$d/lib" -lomp -o "$$t/a.out" 2>/dev/null; \
    rc=$$?; rm -rf "$$t"; \
    if [ $$rc -eq 0 ]; then echo "$$d"; break; fi; \
done)
OMP_SEEN := $(firstword $(wildcard $(OMP_LOOK:%=%/include/omp.h)))
OMP_SAYS := off, the tools run on one thread ($(CC) has no -fopenmp and found no libomp: brew install libomp, then make clean and make)
ifneq ($(OMP_SEEN),)
OMP_SAYS := off, the tools run on one thread ($(CC) has no -fopenmp and does not link the libomp at $(OMP_SEEN:%/include/omp.h=%))
endif
ifneq ($(OMP_DIR),)
OMP_HAVE   := y
OMP_CFLAGS := -Xpreprocessor -fopenmp -isystem $(OMP_DIR)/include
OMP_LDLIBS := -L$(OMP_DIR)/lib -lomp
OMP_SAYS   := on (libomp at $(OMP_DIR))
endif
endif
endif
ifneq ($(OMP_ASKED),y)
OPENMP := $(OMP_HAVE)
else ifneq ($(OMP_HAVE),y)
OMP_SAYS := on (OPENMP=y, though the probe found no way to compile it)
endif
endif
ifeq ($(OPENMP),y)
CFLAGS     += $(OMP_CFLAGS)
LDLIBS     += $(OMP_LDLIBS)
endif
$(info openmp: $(OMP_SAYS))

## the project name and cli prefix are the core's, read from its one
## file that states them, exactly as the core build reads them.
META        = $(CORE)/meta/project.toml
ifneq (,$(wildcard $(META)))
PROJ_NAME  := $(shell sed -n 's/^name[ 	]*=[ 	]*"\([^"]*\)".*/\1/p'       $(META))
CLI_PREFIX := $(shell sed -n 's/^cli_prefix[ 	]*=[ 	]*"\([^"]*\)".*/\1/p' $(META))
endif
NAME_DEFS   = -DGB_NAME='"$(PROJ_NAME)"' -DGB_CLI_PREFIX='"$(CLI_PREFIX)"'

## the core's C the launcher links: libgb, the fft libgb carries, and
## the cli layer, with gbreal.c where the core has it (gbutil.c reads
## its offsets through it from December 2026 on).
CORE_SRC = $(CORE)/src/libgb/dict.c  \
           $(CORE)/src/libgb/error.c \
           $(CORE)/src/libgb/file.c  \
           $(CORE)/src/libgb/fmt.c   \
           $(CORE)/src/libgb/hdr.c   \
           $(CORE)/third_party/pocketfft/pocketfft.c \
           $(CORE)/src/cli/gbcli.c   \
           $(CORE)/src/cli/gbexpr.c  \
           $(CORE)/src/cli/gbutil.c  \
           $(wildcard $(CORE)/src/cli/gbreal.c)

-include src/cli/tools.mk

OWN_SRC = src/cli/main.c src/cli/tools.c src/cli/table.c \
          $(foreach t,$(TOOL_NAMES),$(wildcard tools/$(t)/*.c))

CORE_OBJ = $(CORE_SRC:$(CORE)/%.c=$(BUILD)/core/%.o)
OWN_OBJ  = $(OWN_SRC:%.c=$(BUILD)/%.o)

BIN  = $(BUILD)/$(CLI_PREFIX)active
LINK = $(TOOL_NAMES:%=$(BUILD)/$(CLI_PREFIX)%)

PIN_FILE ?= meta/CORE_PIN

.PHONY: all gen check core-pin test core-tools examples exampleflows clean

all: $(BIN) $(LINK)

$(BIN): $(CORE_OBJ) $(OWN_OBJ)
	@mkdir -p $(dir $@)
	$(CC) $(CORE_OBJ) $(OWN_OBJ) $(LDLIBS) -o $@

$(LINK): $(BIN)
	@ln -sf $(CLI_PREFIX)active $@

$(BUILD)/core/%.o: $(CORE)/%.c
	@mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) $(NAME_DEFS) $(CFLAGS) \
	    $(if $(findstring pocketfft,$<),-Wno-conversion) -c $< -o $@

$(BUILD)/%.o: %.c
	@mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) $(NAME_DEFS) $(CFLAGS) -c $< -o $@

## the registry is generated by the core's codegen against this tree
## (ADR 0014: no script copies), and the check is the same gate the
## core runs on itself.
gen:
	@$(PYTHON) -B $(CORE)/scripts/codegen.py --root .

check:
	@$(PYTHON) -B $(CORE)/scripts/codegen.py --root . --check

## the pin, held (the 2026-09-26 review, c04): the file is one line
## of two fields, the tag resolves to the pinned sha in CORE, and CORE
## is checked out at that sha. each failure names what it found.
core-pin:
	@set -- $$(cat $(PIN_FILE)); \
	if [ $$# -ne 2 ] || ! echo "$$2" | grep -Eqx '[0-9a-f]{40}'; then \
	    echo "core-pin: $(PIN_FILE) is one line, the tag and its" \
	         "40-hex sha; it holds: $$*" >&2; exit 1; fi; \
	tag=$$1; sha=$$2; \
	git -C $(CORE) rev-parse --git-dir >/dev/null 2>&1 || \
	    { echo "core-pin: $(CORE) is not a git checkout; check out the" \
	           "core at $$tag ($$sha) and pass CORE=<that checkout>" >&2; \
	      exit 1; }; \
	got=$$(git -C $(CORE) rev-parse -q --verify "refs/tags/$$tag^{commit}") || \
	    { echo "core-pin: $(CORE) has no tag $$tag;" \
	           "$(PIN_FILE) pins it at $$sha" >&2; exit 1; }; \
	head=$$(git -C $(CORE) rev-parse HEAD) || exit 1; \
	if [ "$$got" != "$$sha" ]; then \
	    echo "core-pin: the tag $$tag resolves to $$got, but" \
	         "$(PIN_FILE) pins $$sha" >&2; exit 1; fi; \
	if [ "$$head" != "$$sha" ]; then \
	    echo "core-pin: $(CORE) is at $$head, but $(PIN_FILE) pins" \
	         "$$sha ($$tag)" >&2; exit 1; fi; \
	echo "core-pin: $(CORE) is at $$sha, the commit $$tag names"

## every tool's tests, each against numpy statements of its spec
## (docs/specs/refraction-statics-v1.md), with the core's tools beside
## them for the inputs. a CORE off the pin is warned about first, not
## refused, so the tests run against an integration checkout, never
## silently.
test: all core-tools
	@$(MAKE) -s core-pin CORE=$(CORE) PIN_FILE=$(PIN_FILE) >/dev/null 2>&1 || \
	    echo "test: warning: $(CORE) is not at the pin $(PIN_FILE) names;" \
	         "the tests run against it anyway (make core-pin says why)" >&2
	@for t in tests/test_*.py; do \
	    $(PYTHON) -B $$t --build $(BUILD) --core $(CORE) || exit 1; done

## the core's own tools, built in the core checkout and linked here so
## the examples and the tests (which make their inputs with spike,
## math and window) find one PATH.
core-tools:
	@$(MAKE) -s -C $(CORE) tools >/dev/null
	@mkdir -p $(BUILD)
	@for t in $(CORE)/build-make/$(CLI_PREFIX)*; do \
	    ln -sf $$(cd $$(dirname $$t) && pwd)/$$(basename $$t) \
	           $(BUILD)/$$(basename $$t); done

## a python-backed tool imports the core's package: the checkout at
## the pin serves it, ahead of any the python has installed.
CORE_PY = PYTHONPATH="$(abspath $(CORE))/python$${PYTHONPATH:+:$$PYTHONPATH}"

examples: all core-tools
	@$(CORE_PY) $(PYTHON) -B $(CORE)/scripts/test_examples.py --root . --build $(BUILD)

## every flow under examples/ through the core's own gate (its
## test_examples.py --flows, never a copy): copied, planned, run, held
## to its check.py, planned idle, and rerun apart by gb repro; the
## self-test first proves the gate can fail. --build is the core's
## build-make, which holds gb and the core's tools, and the gate puts
## it first on PATH; this build goes on PATH before the gate runs, so
## this tree's tools are found behind it, and a python-backed one runs
## its module from python/ above its binary. the examples need numpy.
FLOW_GATE = PATH="$(abspath $(BUILD)):$$PATH" $(CORE_PY) $(PYTHON) -B \
            $(CORE)/scripts/test_examples.py --build $(CORE)/build-make

## FLOW_REQUIRE=--require-deps fails, rather than skips, on a missing
## numpy or matplotlib, as ci runs it.
FLOW_REQUIRE ?=

exampleflows: all core-tools
	@$(FLOW_GATE) --self-test
	@$(FLOW_GATE) --flows examples $(FLOW_REQUIRE)

clean:
	rm -rf $(BUILD)

-include $(CORE_OBJ:.o=.d) $(OWN_OBJ:.o=.d)
