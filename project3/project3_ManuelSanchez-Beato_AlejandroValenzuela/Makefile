# --- Configuración ---
GF      = gfortran
TARGET  = programa.exe

SRC     = src/read_xyz_module.f90 src/calculations_module.f90 src/verlet_module.f90 src/main_program.f90
OBJ     = $(SRC:src/%.f90=src/%.o)

all: $(TARGET)

$(TARGET): $(OBJ)
	$(GF) -o $@ $^

src/%.o: src/%.f90
	$(GF) -c $< -o $@

clean:
	rm -f  src/*.o src/*.mod

