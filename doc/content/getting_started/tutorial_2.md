# Example 2: Transient Heat Transfer

Now let's look at time stepping solvers with the MOOSE-MFEM
[heat transfer problem](https://mooseframework.inl.gov/syntax/MFEM/HeatTransfer.html),
also solved using the mug mesh. Here we will focus on the differences moving
from a static to a time stepping solver with MFEM options. This problem remains
similar to the previous diffusion example but adds a convective boundary at
the top of the mug. We start the interior at zero temperature and hold the
bottom at 1 throughout the solve. The top exchanges heat with the surrounding
medium and the remaining surfaces are insulated.

## Input File

### Time Derivative Kernel

The diffusion kernel from Example 1 represents heat conduction, with a thermal
conductivity of 1 by default. In `[Kernels]` we add a second term, `dT_dt`,
using
[`MFEMTimeDerivativeMassKernel`](https://mooseframework.inl.gov/source/mfem/kernels/MFEMTimeDerivativeMassKernel.html).
This adds the $\rho c_p\,\partial T/\partial t$ term, where the volumetric heat
capacity $\rho c_p$ also defaults to 1.

!listing test/tests/mfem/kernels/heattransfer.i start=[Kernels] end=[BCs]

### Convective Boundary Condition

As discussed we have defined an extra boundary condition to represent heat
exchange between solid surface and a surrounding fluid. This is governed by the
following equation

!equation id=convection equation
q_\text{n} = h(T - T_\infty)

where $q_\text{n}$ is the outward heat flux from the surface, $h$ is the
convective heat transfer coefficient (5 in this example), and $T_\infty$ is the
surrounding temperature (0.5). When the surface is cooler than its surroundings,
heat flows into the mug. To hold the top at zero instead, change the active BCs
to `active = 'bottom top_dirichlet'`.

Unlike Example 1, this input identifies boundaries by their numeric IDs rather
than their names. For the mug mesh used in both examples, `boundary = '1'`
selects the bottom surface and `boundary = '2'` selects the top, equivalent to
`boundary = 'bottom'` and `boundary = 'top'`, respectively. These names and IDs
are defined by the mesh, so the correspondence may differ for other meshes.

!listing test/tests/mfem/kernels/heattransfer.i block=BCs

### Time Stepping

To solve across time we select
[`MFEMTransient`](https://mooseframework.inl.gov/source/mfem/executioners/MFEMTransient.html)
as the type in the
[`Executioner`](https://mooseframework.inl.gov/syntax/Executioner/index.html)
block and setting a time step `dt`, a `start_time`, and an `end_time`.
This applies the default implicit Euler scheme. With `dt = 2` and a run from
0 to 6, we get results at times 2, 4, and 6.

!listing test/tests/mfem/kernels/heattransfer.i block=Executioner

### Assembly Level

In the
[`Executioner`](https://mooseframework.inl.gov/syntax/Executioner/index.html)
block we expose the `assembly_level` setting which defaults to `legacy`. This
tells MFEM how to assemble the
[FEM operator matrices](https://mfem.org/howto/assembly_levels/).
This can be helpful for advanced users and allows for optmisation decisions
balancing memory usage vs compute along side archetectural decisions (e.g. if
using GPU acceleration is is advisable to select a level other than `legacy`).
For now we will not utilize this setting but it is useful to have an awareness
off.

!listing test/tests/mfem/kernels/heattransfer.i block=Executioner start=assembly_level end=dt

### Inactive Auxiliary Variable

This input also defines `average_temperature`. The
[`MFEMScalarTimeAverageAux`](https://mooseframework.inl.gov/source/mfem/auxkernels/MFEMScalarTimeAverageAux.html)
kernel averages temperature over time at each location. To calculate it,
remove the `inactive` setting from both `[AuxVariables]` and `[AuxKernels]`.
The CSV line sampler is set up for `temperature`. To sample the average
instead, set `variable = 'average_temperature'` in `[line_sample]`.

!listing test/tests/mfem/kernels/heattransfer.i block=AuxVariables AuxKernels

## Running the Problem

This example can be started in an active
[Canary container](getting_started/container-instructions.md)
by running the following from the MOOSE repository root:

```bash
# Go to test directory
cd test
/opt/moose/bin/moose_test-opt -i tests/mfem/kernels/heattransfer.i
# output expected in:
# <moose-root>/test/OutputData/HeatTransfer
```

The current configuration produces the following CSV line samples:

```
heattransfer_line_sample_0001.csv
heattransfer_line_sample_0002.csv
heattransfer_line_sample_0003.csv
```

Plot `temperature_0` against `x_2` (height) for all three files to see how the
temperature changes between the bottom and the top of the mug. The bottom
stays at 1, and the top warms from about 0.445 at time 2 to 0.498 at time 6,
approaching the surrounding temperature of 0.5 over these three steps.

!content pagination previous=getting_started/tutorial-1.md next=getting_started/tutorial-3.md
