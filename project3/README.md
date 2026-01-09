
# Molecular Dynamics Code 

This project implements a simple Molecular Dynamics (MD) simulation code
based on the Lennard-Jones potential. The goal is to illustrate the basic
concepts of MD simulations, including distance computation, potential and
kinetic energy evaluation, and time integration using the Verlet algorithm.

This project was developed as part of a university assignment.

---

## Directory structure
|-src/
||-main.f90
||-module_energies.f90
||-module_read_distances.f90
||-module_acceleration.f90
||-module_verlet.f90
||-compiler
|-test/
||-dyn.out
||-trajectory.xyz
||-notes
|-doc/
|-README.md
|-INSTALL.md
|-LICENSE
|-AUTHORS

- `src/` contains all the Fortran source files.
- `tests/` contains simple tests to check the correctness of the code.
- `README.md` provides a general description of the project.
- `INSTALL.md` explains how to compile and run the code.
- `LICENSE` specifies the license of the project.
- `AUTHORS` lists of the names of all contributors.

---

## Features

- Computation of interatomic distances
- Lennard-Jones potential energy calculation
- Kinetic and total energy evaluation
- Force and acceleration computation
- Time integration using the Verlet algorithm
- Output of energies and trajectory files

---

## Units

- Distance: Å
- Time: ps
- Mass: g/mol
- Energy: kJ/mol

---

## Compilation and execution

See the file `INSTALL.md` for compilation and execution instructions.

---

## License

This project is distributed under the MIT License. See the `LICENSE` file for
more information.
