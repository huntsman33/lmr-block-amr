# amr_files.mk: the AMR runtime sources compiled into lmr with WITH_AMR=1.
# Included by src/lmr/makefile with AMR_DIR set to this directory.
LMR_AMR_FILES := $(AMR_DIR)/coarsefine.d \
	$(AMR_DIR)/halo.d \
	$(AMR_DIR)/post.d \
	$(AMR_DIR)/regrid.d \
	$(AMR_DIR)/richardson.d \
	$(AMR_DIR)/subcycle.d \
	$(AMR_DIR)/adapt.d \
	$(AMR_DIR)/blocks.d \
	$(AMR_DIR)/forest.d \
	$(AMR_DIR)/gridinterp.d \
	$(AMR_DIR)/transfer.d \
	$(AMR_DIR)/startstate.d \
	$(AMR_DIR)/simfiles.d
