# Example 4: Magneto-statics

This example solves a magneto-static solenoid problem using
`coil_magnetostatic.i`. Here we introduce a curl calculation and show how one
MOOSE input file can use a field calculated by another.

## Input File

### Meshing

Here our mesh is more complex than some of the previous examples. It is
composed of three blocks:

- block_1 the solenoid in white
- block_2 the surrounding domain box in red
- block_3 the central core in green

The central core is a separate mesh region but has no distinct magnetic
material properties in this example.

!style halign=center
!media media/example-4-mesh.png style=width:70% alt=A red translucent box around a white solenoid with a green cylinder suspended running through its core. The solenoid has four turns before its wires break the spiral and meet the top surface of the red box.

### Field Spaces and Curl

In this problem setup we solve for the magnetic vector potential`a_field` and
calculate the magnetic flux density `b_field` using $\mathbf{B} = \nabla
\times \mathbf{A}$. This can be achieved using the `MFEMCurlAux` kernel. This
requires its source and variable to be in an `ND` and `RT` finite element
space respectively. `CONSTANT` order for the `RT` finite element space selects
the lowest-order elements and does not impose a uniform magnetic field
throughout the mesh.

As with the gradient calculation in example 1, the `b_field` is the product of
an auxiliary calculation performed after the solve, with `execute_on =
TIMESTEP_END`.

!listing test/tests/electromagnetics/solenoid/coil_magnetostatic.i block=FESpaces Variables AuxVariables AuxKernels

### Tangential Boundary Condition

There are 4 surfaces for boundary conditions to apply to in this example as
shown here. Surface 1 (blue), 2 (yellow), and 4 (cyan) mark the top side of the
mesh for the box and the solenoid. Surface 3 (pink) corresponds to the
remaining sides of the box.

!style halign=center
!media media/example-4-surfaces.png style=width:70% alt=A box with surfaces marked in different colour. Two circles on the top side yellow and blue marking where the solenoid breaks the surface.

`MFEMVectorTangentialDirichletBC` applies a Dirichlet boundary for the
tangential component of `a_field` on boundaries 1, 2, and 4. The
`vector_coefficient` names a vector function, defined here using
`ParsedVectorFunction` with a separate expression for each component. All three
expressions are zero, so the tangential component is fixed to zero without
setting limits on the normal component. A symbol for use in these expression
definitions `kappa` is defined but not used.

!listing test/tests/electromagnetics/solenoid/coil_magnetostatic.i block=Functions BCs

### Physics Kernels and Solver

`MFEMCurlCurlKernel` supplies the curl-curl term, using the material property
`reluctivity` as its coefficient. `MFEMVectorFEDomainLFKernel` supplies the
current source. Its `vector_coefficient` refers to the variable
`current_density`, allowing a calculated field to provide the source instead
of a constant or an analytical function. `block = '1'` applies this source only
within the solenoid.

!listing test/tests/electromagnetics/solenoid/coil_magnetostatic.i block=Kernels

A GMRES solver is used again, this time with `MFEMHypreAMS`, a preconditioner
designed for Maxwell problems. Its `fespace` identifies the space used for
`a_field`. The new setting `singular = true` tells AMS that this is a curl-curl
system without a mass term.

!listing test/tests/electromagnetics/solenoid/coil_magnetostatic.i block=Solvers

### MultiApps and Transfers

The ability to utilize multiple MOOSE applications to run a simulation is one
of its most powerful features.The `MultiApps` block runs another input file as
part of a simulation. `FullSolveMultiApp` completes the solve in
`coil_open_coil_source.i`, which calculates the current density in the coil. `execute_on = INITIAL` runs this before the main magnetic solve.

`MultiAppMFEMCopyTransfer` then copies that field into the main problem.
`from_multi_app` selects the sub-application, `source_variables` names the
variable to be copied, and `variables` names the receiving variable in the
current input file. Both are called `current_density` here. This is a direct
copy, so the meshes and field spaces must use same `ND` space.

!listing test/tests/electromagnetics/solenoid/coil_magnetostatic.i block=MultiApps Transfers

## Running the Problem

This example can be started in an active
[Canary container](getting_started/container-instructions.md)
by running the following from the Canary repository root:

```bash
cd test/tests/electromagnetics/solenoid
/opt/moose/bin/moose_test-opt -i coil_magnetostatic.i
# magnetic field output: OutputData/CurlCurl
```

`MFEMParaViewDataCollection` writes the fields for viewing in ParaView.

!content pagination previous=getting_started/example-3.md
