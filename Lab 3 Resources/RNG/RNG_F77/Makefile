# ============================================================================
# Name        : Makefile
# Author      : 
# Version     :
# Copyright   : Your copyright notice
# ============================================================================

.PHONY: all clean

all: src/PI_RAN3.f90
	mpif90 -O2 -g -o bin/<adapt> \
		src/<adpt>

clean:
	rm -f bin/<adapt> *.mod
