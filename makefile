# makefile for lmr-amr, the block-structured AMR tool for Eilmer 5 (Stage A).
#
# Builds against the sources of a gdtk checkout (geom, nm, ntypes and gzip
# only; no lmr core file). Point GDTK_SRC at its src directory:
#   make GDTK_SRC=~/gdtk/src            build lmr-amr (FLAVOUR=fast by default)
#   make install                        also copy lmr-amr to $(INSTALL_DIR)/bin, amr.lua to $(INSTALL_DIR)/lib
#   make test                           unit tests of the forest and grid interpolation
#
# Inside a gdtk tree (this directory as src/lmr/amr) the default ../.. works.
# The runtime part (coarsefine.d, listed in amr_files.mk) is not built here:
# it is compiled into lmr by the lmr makefile with WITH_AMR=1 (patches/0002).

DMD ?= ldc2
FLAVOUR ?= fast
INSTALL_DIR ?= $(HOME)/gdtkinst

ifneq ($(wildcard ../../geom/geom_files.mk),)
    GDTK_SRC ?= ../..
else
    GDTK_SRC ?= $(HOME)/gdtk/src
endif
ifeq ($(wildcard $(GDTK_SRC)/geom/geom_files.mk),)
    $(error GDTK_SRC=$(GDTK_SRC) is not a gdtk src directory; use make GDTK_SRC=/path/to/gdtk/src)
endif
SRC_DIR := $(GDTK_SRC)
AMR_LUA := $(firstword $(wildcard lua/amr.lua ../lua-modules/amr.lua))

GEOM_DIR := $(SRC_DIR)/geom
include $(GEOM_DIR)/geom_files.mk

NM_DIR := $(SRC_DIR)/nm
include $(NM_DIR)/nm_files.mk

NTYPES_FILES := $(SRC_DIR)/ntypes/complex.d
GZIP_FILES := $(SRC_DIR)/extern/gzip/gzip.d

AMR_LIB_FILES := simfiles.d gridinterp.d forest.d transfer.d adapt.d blocks.d startstate.d
AMR_MAIN := lmramr.d
DEP_FILES := $(GEOM_D_FILES) $(NM_FILES) $(NTYPES_FILES) $(GZIP_FILES)

DFLAGS := -w -dip1008 -I$(SRC_DIR) -I$(SRC_DIR)/extern/gzip
ifeq ($(FLAVOUR), debug)
    DFLAGS += -g --d-debug
else
    # Optimised, but keep bounds checks and asserts: this is an offline tool.
    DFLAGS += -g -O2
endif
DLINKFLAGS := -L-ldl

lmr-amr: $(AMR_MAIN) $(AMR_LIB_FILES) $(DEP_FILES)
	$(DMD) $(DFLAGS) -of=lmr-amr $(AMR_MAIN) $(AMR_LIB_FILES) $(DEP_FILES) $(DLINKFLAGS)

amr_test: amr_test.d $(AMR_LIB_FILES) $(DEP_FILES)
	$(DMD) $(DFLAGS) -of=amr_test amr_test.d $(AMR_LIB_FILES) $(DEP_FILES) $(DLINKFLAGS)

test: amr_test
	./amr_test

install: lmr-amr
	mkdir -p $(INSTALL_DIR)/bin $(INSTALL_DIR)/lib
	cp lmr-amr $(INSTALL_DIR)/bin/
	cp $(AMR_LUA) $(INSTALL_DIR)/lib/

clean:
	- rm -f lmr-amr amr_test *.o

.PHONY: test install clean
