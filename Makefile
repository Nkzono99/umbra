# make            optimized build (build/umbra)
# make DEBUG=1    checks on (build-debug/umbra)
# make FC=mpif90 GNU=1   GNU compilers
FC    ?= mpiifx
ifeq ($(origin FC),default)
FC    := mpiifx
endif
ifdef GNU
OPT   = -O3 -march=native -fopenmp-simd -ffree-line-length-none
DBG   = -O0 -g -fcheck=all -Wall -Wno-unused-dummy-argument -ffpe-trap=invalid,zero -ffree-line-length-none
MODF  = -J
else
# -ftz: numbers below 1e-308, left by waves that fade ahead of their front, cost about 100 cycles each
OPT   = -O3 -xHost -qopt-zmm-usage=high -qopenmp-simd -heap-arrays -fp-model precise -ftz
DBG   = -O0 -g -check all,nouninit -traceback -warn all,noexternals -fpe0 -heap-arrays
MODF  = -module 
endif
ifdef DEBUG
B      = build-debug
FFLAGS ?= $(DBG)
else
B      = build
FFLAGS ?= $(OPT)
endif

SRC = text param parallel config bisection boxes grid u2v set_dt limiter flux_solver body sweep boundary diffusion domain problems output stopwatch umbra
OBJ = $(SRC:%=$(B)/%.o) $(B)/text_c.o $(B)/file_c.o

$(B)/umbra: $(OBJ)
	$(FC) $(FFLAGS) -o $@ $(OBJ) -lpthread

$(B)/%.o: src/%.f90 | $(B)
	$(FC) $(FFLAGS) $(MODF)$(B) -c $< -o $@

$(B)/%_c.o: src/%.c | $(B)
	$(CC) -O2 -Wall -c $< -o $@

$(B):
	mkdir -p $@

# module dependencies
$(B)/config.o: $(B)/text.o
$(B)/flux_solver.o: $(B)/param.o
$(B)/boxes.o: $(B)/text.o $(B)/config.o $(B)/parallel.o $(B)/bisection.o
$(B)/grid.o: $(B)/param.o $(B)/config.o $(B)/parallel.o $(B)/boxes.o
$(B)/u2v.o: $(B)/param.o $(B)/grid.o $(B)/text.o
$(B)/set_dt.o: $(B)/param.o $(B)/grid.o
$(B)/body.o: $(B)/param.o $(B)/config.o $(B)/grid.o
$(B)/sweep.o: $(B)/param.o $(B)/config.o $(B)/grid.o $(B)/limiter.o $(B)/flux_solver.o $(B)/body.o
$(B)/boundary.o: $(B)/param.o $(B)/config.o $(B)/parallel.o $(B)/boxes.o $(B)/grid.o
$(B)/diffusion.o: $(B)/param.o $(B)/config.o $(B)/parallel.o $(B)/boxes.o $(B)/grid.o $(B)/body.o
$(B)/problems.o: $(B)/param.o $(B)/config.o $(B)/grid.o $(B)/text.o
$(B)/output.o: $(B)/param.o $(B)/config.o $(B)/parallel.o $(B)/boxes.o $(B)/grid.o $(B)/text.o
$(B)/domain.o: $(B)/param.o $(B)/text.o $(B)/config.o $(B)/parallel.o $(B)/boxes.o $(B)/grid.o $(B)/body.o $(B)/diffusion.o
$(B)/stopwatch.o: $(B)/parallel.o $(B)/text.o
$(B)/umbra.o: $(filter-out $(B)/umbra.o,$(OBJ))

.PHONY: clean
clean:
	rm -rf build build-debug
