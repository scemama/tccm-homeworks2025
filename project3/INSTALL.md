# Installation and Usage Instructions

This document explains how to compile and run the Molecular Dynamics code.

---

## Requirements

To compile and run the code, you need:

- A Unix/Linux environment
- A Fortran compiler (tested with `gfortran`)

---

## Compilation

1. Move to the `src/` directory.

2. Execute "./compiler". It is a file that compile the program using the command gfortran module_acceleration.f90 module_energies.f90 module_read_distances.f90 module_verlet.f90 main.f90 -o dynamics.exe.

---

## Execution

Make sure the input file (for example inp.txt) is present in the working directory. Run the program with: ./dynamics.exe

The program produces output files that include:

- dyn.out: file that contains the number of lines in the input file, the number of atoms, the number of configurations, the box parameters, the initial coordinates and masses, and the initial values of MD with Velocity-Verlet.

- trajectory.xyz: file that contains the atomic positions at each step of the dynamics. It can be visualized using programs such as VMD or Molden to observe the motion of the atoms. 


