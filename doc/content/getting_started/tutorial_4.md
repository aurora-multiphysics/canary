# Example 4: Magneto-statics

This example solves a magneto-static solenoid problem using
`coil_magnetostatic.i`. We first calculate the current density in the wire,
then use it to solve for the magnetic field in the whole domain. Along the way
we will see how one MOOSE input file can use a field calculated by another.

## Input File

### Meshing

Here our mesh is more complex than some of the previous examples. It is
composed of three blocks:

- block_1 the solenoid in white
- block_2 the surrounding domain box in red
- block_3 the central core in green

The central core is a separate mesh region. All three blocks use a reluctivity
of 1, where reluctivity is the inverse of magnetic permeability.

!style halign=center
!media media/tutorial-4-mesh.png style=width:70% alt=A red translucent box around a white solenoid with a green cylinder suspended running through its core. The solenoid has four turns before its wires break the spiral and meet the top surface of the red box.

### Field Spaces and Curl

In this problem setup we solve for the magnetic vector potential `a_field` and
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
!media media/tutorial-4-surfaces.png style=width:70% alt=A box with surfaces marked in different colour. Two circles on the top side yellow and blue marking where the solenoid breaks the surface.

`MFEMVectorTangentialDirichletBC` applies a Dirichlet boundary for the
tangential component of `a_field` on boundaries 1, 2, and 4. The
`vector_coefficient` names a vector function, defined here using
`ParsedVectorFunction` with a separate expression for each component. All three
expressions are zero, so the tangential component is fixed to zero without
setting limits on the normal component. A symbol for use in these expression
definitions `kappa` is defined but not used.

On boundary 3, the weak form gives the natural boundary condition. This sets
the tangential component of the magnetic field intensity $\mathbf{H}$ to zero,
where $\mathbf{H} = \nu\mathbf{B}$ and $\nu$ is the reluctivity.

!listing test/tests/electromagnetics/solenoid/coil_magnetostatic.i block=Functions BCs

### Physics Kernels and Solver

The magnetic solve uses

!equation
\nabla \times (\nu\,\nabla \times \mathbf{A}) = \mathbf{J}.

`MFEMCurlCurlKernel` supplies the left-hand side, using the material property
`reluctivity` as its coefficient. `MFEMVectorFEDomainLFKernel` supplies the
current source $\mathbf{J}$ from the `current_density` field. `block = '1'`
applies this source only within the solenoid.

!listing test/tests/electromagnetics/solenoid/coil_magnetostatic.i block=Kernels

A GMRES solver is used again, this time with `MFEMHypreAMS`, a preconditioner
designed for Maxwell problems. Its `fespace` identifies the space used for
`a_field`. The curl of a gradient is zero, so adding a gradient that respects
the boundary conditions leaves $\mathbf{B}$ unchanged. These gradient modes
make the curl-curl system singular. The setting `singular = true` tells AMS
to handle this case.

!listing test/tests/electromagnetics/solenoid/coil_magnetostatic.i block=Solvers

### MultiApps and Transfers

The `[MultiApps]` block lets us run another input file as part of the
simulation. Here `FullSolveMultiApp` runs `coil_open_coil_source.i` to
completion. Setting `execute_on = INITIAL` runs it before the magnetic solve.

The sub-application takes block 1 from `coil.gen` to make the `wire` submesh.
It solves a steady diffusion equation there for the electric potential $V$
with conductivity set to 1. Terminal 1 is held at $+500$ and terminal 2 at
$-500$. After the solve, `MFEMGradAux` calculates the current density as
$-62.83185\,\nabla V$ using the `scale_factor` in the input.
`MFEMSubMeshTransfer` then maps this field from the wire submesh onto the full
mesh as `current_density`.

!listing test/tests/electromagnetics/solenoid/coil_open_coil_source.i block=SubMeshes BCs AuxKernels Transfers

`MultiAppMFEMCopyTransfer` then copies `current_density` from the
sub-application into the main problem, where it supplies the source for
`a_field`. `from_multi_app` selects the sub-application, `source_variables`
names the field to copy, and `variables` names the receiving field. This is a
direct copy of degrees of freedom, so we use the same full mesh and
first-order `ND` space in both problems.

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

Open `OutputData/CurlCurl/Run<N>/Run<N>.pvd` in ParaView and click **Apply**.
Go to the final timestep and color by the magnitude of `b_field`. A slice
through the coil axis shows the flux density inside the coil and in the
surrounding domain. To see its direction, add glyphs oriented by `b_field`.

!content pagination previous=getting_started/tutorial-3.md
