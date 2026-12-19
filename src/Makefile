F90=mpifort
#F90=ifort
DEPS = 
FLAGS= -O3 -march=native
OBJ = preclib.o vars.o read_input.o read_dat.o sigma_real.o  kg4vasp.o

%.o: %.f90 $(DEPS)
	$(F90) -c -o $@ $< $(FLAGS)

kg4vasp.x: $(OBJ)
	$(F90) -o $@ $^ $(FLAGS)


PHONY: clean

clean:
	rm -f *.o *.mod *.x
