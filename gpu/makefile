# makefile for the GPU spike (see README.md).
#
#   make cpu        amr-cpu-{4,8}[-fp32]   OpenMP, from the same source
#   make gpu        amr-gpu-{4,8}[-fp32]   CUDA (NVCC=/path/to/nvcc if it is not on the PATH)
#
# The number is the block side in cells. Both link the block forest of lmr-amr (D) as
# libamrforest.so. GDTK_SRC is the src directory of a gdtk checkout, as in ../makefile.

GDTK_SRC ?= $(HOME)/gdtk/src
DMD ?= ldc2
NVCC ?= nvcc
CXX ?= g++

GEOM_DIR := $(GDTK_SRC)/geom
include $(GEOM_DIR)/geom_files.mk
NM_DIR := $(GDTK_SRC)/nm
include $(NM_DIR)/nm_files.mk

D_FILES := forest_c.d $(addprefix ../, adapt.d forest.d gridinterp.d transfer.d simfiles.d) \
	$(GEOM_D_FILES) $(NM_FILES) $(GDTK_SRC)/ntypes/complex.d $(GDTK_SRC)/extern/gzip/gzip.d

LIB := -L. -lamrforest -Wl,-rpath,'$$ORIGIN'
CXXFLAGS := -x c++ -std=c++17 -O3 -march=native -ffast-math -fno-finite-math-only -fopenmp
# Native code for the GPU at hand (8.6: RTX 30 series); without it the driver compiles PTX itself,
# and refuses PTX from a newer toolkit than it knows.
CUDA_ARCH ?= sm_86
NVFLAGS := -std=c++17 -O3 --extended-lambda -arch=$(CUDA_ARCH)

cpu: amr-cpu-4 amr-cpu-8 amr-cpu-4-fp32 amr-cpu-8-fp32
gpu: amr-gpu-4 amr-gpu-8 amr-gpu-4-fp32 amr-gpu-8-fp32

libamrforest.so: $(D_FILES)
	$(DMD) -w -dip1008 -O2 -release -shared -relocation-model=pic -I$(GDTK_SRC) -I$(GDTK_SRC)/extern/gzip \
		-of=$@ $(D_FILES)

amr-cpu-%-fp32: amr_gpu.cu libamrforest.so
	$(CXX) $(CXXFLAGS) -DBS=$* -DFP32 -o $@ $< -x none $(LIB)
amr-cpu-%: amr_gpu.cu libamrforest.so
	$(CXX) $(CXXFLAGS) -DBS=$* -o $@ $< -x none $(LIB)
amr-gpu-%-fp32: amr_gpu.cu libamrforest.so
	$(NVCC) $(NVFLAGS) -DBS=$* -DFP32 -o $@ $< -L. -lamrforest -Xlinker -rpath -Xlinker '$$ORIGIN'
amr-gpu-%: amr_gpu.cu libamrforest.so
	$(NVCC) $(NVFLAGS) -DBS=$* -o $@ $< -L. -lamrforest -Xlinker -rpath -Xlinker '$$ORIGIN'

clean:
	- rm -f amr-cpu-* amr-gpu-* *.so *.o

.PHONY: cpu gpu clean
