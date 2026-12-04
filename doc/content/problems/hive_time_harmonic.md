# HIVE Induction Heating: a Time-Harmonic A-V Solve with a Tree-Cotree Gauge

HIVE (Heating by Induction to Verify Extremes) is a UKAEA facility that tests fusion components under high
heat flux by heating them with an induction coil. This example models a coil of that kind: an oval copper coil
of two turns, carrying an alternating current of 1500 A rms at 100 kHz, above a conducting target. It
computes the current induced in the target, the heat it deposits there and in the coil, and the impedance of
the coil.

It shows how to set up a frequency-domain eddy current problem with the MFEM backend of MOOSE:

- an A-V formulation, with the current driven into the coil through its terminals by an electric potential
  that exists only in the coil, and induced alone in the target;
- a tree-cotree gauge, through
  [MFEMComplexTreeCotreeGaugeEssentialConstraint](https://mooseframework.inl.gov/source/mfem/constraints/MFEMComplexTreeCotreeGaugeEssentialConstraint.html),
  which makes the vector potential unique where nothing else does: in the vacuum, and in the coil;
- an essential constraint, through
  [MFEMComplexScalarEssentialConstraint](https://mooseframework.inl.gov/source/mfem/constraints/MFEMComplexScalarEssentialConstraint.html),
  that holds the electric potential at zero outside the coil but leaves it free on the coil surface;
- a check of the solution against the balance of complex power at the coil terminal.

The complex power the source delivers through the coil terminal matches the Joule heating in the coil and
target, and the magnetic energy, to $2 \times 10^{-8}$. The gauge-invariant results match to $10^{-9}$ with and
without the gauge, and on one, two and four processes, while the vector potential itself is unique and
independent of the partitioning only with the gauge.

This example uses the MFEM backend of MOOSE, so it requires an application built with MFEM support. It is
skipped by `./run_tests` when that capability is absent.

## Problem Specification id=specification

| Quantity | Value |
| :- | :- |
| Coil | an oval spiral of two turns, of copper tube about 5.5 mm across |
| Coil conductivity | $\sigma_c = 5.8 \times 10^6$ S/m |
| Coil terminals | `coil_in` and `coil_out`, the ends of the two leads, in the plane `terminal_plane` |
| Drive | 1500 A rms (2121.3 A peak) at $f = 100$ kHz, a uniform current density over `coil_in` |
| Target | a block 23 mm wide, 31 mm deep and 52 mm long, around a pipe 150 mm long |
| Pipe | 15 mm outside and 12 mm inside diameter; its bore is vacuum |
| Target conductivity | $\sigma_t = 3.5 \times 10^6$ S/m |
| Gap | 2.4 mm between the coil and the top of the block, at the closest |
| Surroundings | vacuum, to a box about 0.3 m across, whose surface is `exterior` and `terminal_plane` |
| Mesh | 103,461 first-order tetrahedra; edge lengths about 1.5 mm in the coil and 2 mm in the target |

Every field is a complex phasor, $X(t) = \operatorname{Re}\left(X e^{i \omega t}\right)$ with $\omega = 2 \pi f$, whose
modulus is the peak amplitude.

## Formulation id=formulation

The unknowns are the magnetic vector potential $\vec{A}$, in $H(\mathrm{curl})$ on the whole mesh, and an electric
potential $V$, in $H^1$, in the coil. The electric field and current density are

!equation
\vec{E} = -\nabla V - i \omega \vec{A}, \qquad \vec{J} = \sigma \vec{E},

and they satisfy Ampère's law and, in the coil, conservation of current,

!equation
\nabla \times \left( \nu \nabla \times \vec{A} \right) + i \omega \sigma \vec{A} + \sigma \nabla V = 0,
\qquad
-\nabla \cdot \left( \sigma \nabla V + i \omega \sigma \vec{A} \right) = 0,

with $\nu = 1/\mu_0$ throughout and $\sigma \nabla V$ only in the coil. The current in the target is induced by
$-i \omega \vec{A}$ alone. Displacement current is neglected: $\omega \epsilon_0 / \sigma$ is of order $10^{-12}$ in
the conductors, and the wavelength in free space, 3 km, is far longer than anything in the model. The skin
depth $\delta = \sqrt{2 / \omega \mu_0 \sigma}$ is 0.66 mm in the coil and 0.85 mm in the target.

In weak form, with $\vec{A}'$ and $V'$ the test functions, the kernels are

| Kernel | Component | Term | Blocks |
| :- | :- | :- | :- |
| `MFEMCurlCurlKernel` | real | $\left( \nu \nabla \times \vec{A}, \nabla \times \vec{A}' \right)$ | all |
| `MFEMVectorFEMassKernel` | imaginary | $\left( \omega \sigma \vec{A}, \vec{A}' \right)$ | coil, target |
| `MFEMMixedVectorGradientKernel` | real | $\left( \sigma \nabla V, \vec{A}' \right)$ | coil |
| `MFEMDiffusionKernel` | real | $\left( \sigma \nabla V, \nabla V' \right)$ | coil |
| `MFEMMixedVectorGradientKernel`, transposed | imaginary | $\left( \omega \sigma \vec{A}, \nabla V' \right)$ | coil |

each the real or imaginary component of an `MFEMComplexKernel`, or of an `MFEMMixedSesquilinearFormKernel` where
it couples $\vec{A}$ and $V$, which carries the `block` restriction.

### The Gauge id=gauge

The system above is singular. A gradient can be added to $\vec{A}$ without changing anything physical:

- in the vacuum, where there is no $i \omega \sigma \vec{A}$ term,
  $\nabla \times (\vec{A} + \nabla \psi) = \nabla \times \vec{A}$;
- in the coil, $V$ absorbs it, since $\vec{A} + \nabla \psi$ and $V - i \omega \psi$ give the same $\vec{E}$.

Only in the target, which has the $i \omega \sigma \vec{A}$ term and no $V$, is $\vec{A}$ unique. The null space is
therefore the gradients of functions $\psi$ that vanish on the target and on the boundary where $\vec{A}$ is
fixed. The tree-cotree gauge removes exactly this. On the vacuum and the coil, it sets the degrees of freedom
of $\vec{A}$ on the edges of a spanning tree to zero, which fixes $\psi$ by integrating along the tree. The
tree is grown from the edges already fixed by the boundary condition on $\vec{A}$ and from the target, which
seed it but are not themselves gauged:

!listing canary/test/tests/electromagnetics/hive/time-harmonic/ComplexAVForm_base.i block=Constraints

The gauge picks one $\vec{A}$, and with it one $V$ inside the coil, among many that are physically the same.
$\vec{B}$, $\vec{E}$, $\vec{J}$ and everything derived from them are unchanged by it. The spanning tree is built
from the geometry of the mesh, so it, and the gauged $\vec{A}$, do not depend on how the mesh is partitioned.

### The Electric Potential id=potential

The mixed bilinear forms that couple $\vec{A}$ and $V$ need both on the same mesh, so $V$ is defined on the whole
mesh rather than on a submesh of the coil, though it has an equation only in the coil. Everywhere else it is
held at zero:

- in the vacuum and target, by `MFEMComplexScalarEssentialConstraint` with
  `constrain_subdomain_boundary = false`, which fixes the degrees of freedom inside those blocks but not on
  their boundary, so that $V$ stays free on the surface of the coil;
- on the outer boundary, which the constraint therefore leaves out, by Dirichlet conditions on `exterior` and
  on `terminal_plane_insulator`.

`terminal_plane_insulator` is the part of `terminal_plane` made of faces that do not touch the coil. A
Dirichlet condition on `terminal_plane` itself would also fix $V$ on the edges of the coil terminals, where it
must be free. It was added to the mesh by `add_insulator_sideset.py`, and covers every node of the terminal
plane outside the coil.

## Boundary Conditions id=bcs

| Condition | Boundary | Object |
| :- | :- | :- |
| $\vec{n} \times \vec{A} = 0$ | `coil_in`, `coil_out`, `terminal_plane`, `exterior` | `MFEMComplexVectorTangentialDirichletBC` |
| Ground, $V = 0$ | `coil_out` | `MFEMComplexScalarDirichletBC` |
| Drive, $-\vec{J} \cdot \vec{n} = I / S_\text{in}$ | `coil_in` | `MFEMComplexIntegratedBC` |
| Insulator, $V = 0$ | `exterior`, `terminal_plane_insulator` | `MFEMComplexScalarDirichletBC` |

The first makes $\vec{B} \cdot \vec{n} = 0$ on the outer boundary, and keeps the current normal to the terminals.
The drive is the natural boundary condition of the equation for $V$, so the current through the terminal is
exactly $I$ when $S_\text{in}$ is the area of `coil_in` in the mesh, $2.351446 \times 10^{-5}$ m$^2$. The input
also has a commented-out alternative that fixes the voltage of `coil_in` instead.

`MFEMComplexIntegratedBC` must be given its `ImagComponent`, here zero: leaving it out crashes the solve.

## Postprocessing id=postprocessing

The fields written for ParaView to `OutputData/HIVETimeHarmonic` are $\vec{A}$, $V$, $\nabla V$, $\vec{E}$, $\vec{B}$
and the Joule heating density. The postprocessors are computed by
[MFEMComplexVectorPeriodAveragedPostprocessor](https://mooseframework.inl.gov/source/mfem/postprocessors/MFEMComplexVectorPeriodAveragedPostprocessor.html),
which integrates $\tfrac{1}{2} k \operatorname{Re}\left( \vec{u} \cdot \vec{v}^* \right)$, the average over a period of
$k \, \vec{u}(t) \cdot \vec{v}(t)$:

| Postprocessor | Quantity |
| :- | :- |
| `CoilJoulePower`, `TargetJoulePower` | the time-averaged Joule power $P = \tfrac{1}{2} \int \sigma \lvert \vec{E} \rvert^2$ |
| `MagneticEnergy` | the time-averaged magnetic energy $W_m = \tfrac{1}{4} \int \nu \lvert \vec{B} \rvert^2$, with $k = \nu / 2$ |
| `VacuumVectorPotential` | $\tfrac{1}{2} \int_\text{vacuum} \lvert \vec{A} \rvert^2$, which depends on the gauge |
| `terminal_voltage` | $V$ at the centroid of `coil_in`, relative to the grounded `coil_out` |

The voltage of `coil_in` is gauge invariant, since $\psi$ vanishes there, but `VacuumVectorPotential` is not.
It is there to show that the gauge fixes $\vec{A}$, and the tests compare it so that they would fail without
the gauge.

$\vec{E}$ needs care outside the conductors. It is the electric field in the coil and the target, but not in
the vacuum: there the eddy current model does not determine it, and in the layer of vacuum elements touching the
coil $\nabla V$ carries the drop of $V$ to zero. `joule_heating_density`, whose real part is the time-averaged
$\tfrac{1}{2} \sigma \lvert \vec{E} \rvert^2$, takes $\sigma$ as its coefficient, so it is the heating density
of the coil in the coil and of the target in the target, and zero in the vacuum. It is projected in the $L^2$
sense (`projection = l2`) rather than sampled at the nodes of its space: the skin is thinner than the elements,
and only the projection keeps the power in each element equal to the power dissipated there, as a heat source
for a thermal model needs. Sampled at the centres of the elements, it carried 7.5% less power into the target
than `TargetJoulePower`.

## Solver id=solver

The complex system is solved directly with MUMPS. It takes about 14 s on one process and 7 s on four, and
needs about 4 GB of memory on one process.

The problem is set out in `ComplexAVForm_base.i`:

!listing canary/test/tests/electromagnetics/hive/time-harmonic/ComplexAVForm_base.i

which `ComplexAVForm.i` includes, setting the orders of the spaces and the names of the outputs:

!listing canary/test/tests/electromagnetics/hive/time-harmonic/ComplexAVForm.i

## Files id=files

| File | Role |
| :- | :- |
| `ComplexAVForm.i` | The solve, at first order. This is the input to run, and the one the tests run. |
| `ComplexAVForm_second_order.i` | The solve at second order, which needs about 23 GB on one process (see [Mesh Resolution](#resolution)). |
| `ComplexAVForm_base.i` | The problem both of them include: everything but the orders of the spaces and the outputs. |
| `vac_oval_coil_solid_target_coarse_labelled_exterior.e` | The mesh, with the `terminal_plane_insulator` sideset added. |
| `add_insulator_sideset.py` | Adds the `terminal_plane_insulator` sideset to a mesh that lacks it. Needs only scipy. |
| `plot_hive_heating.py` | Renders the figure below with ParaView's `pvbatch`. |
| `power_balance.py` | Checks the [balance of complex power](#power-balance) at the terminal, with `pvbatch`. |

## Running id=running

```bash
cd test/tests/electromagnetics/hive/time-harmonic
mpirun -n 4 moose_test-opt -i ComplexAVForm.i
pvbatch plot_hive_heating.py        # the figure, into doc/content/media
pvbatch power_balance.py            # the power balance
```

`OutputData/HIVETimeHarmonicCSV.csv` holds the postprocessors and
`OutputData/HIVETimeHarmonicCSV_terminal_voltage_0001.csv` the terminal voltage. Without the gauge, the
solve is run with `Constraints/active=insulator_potential`.

## Results id=results

On this mesh, which is [not converged](#resolution) in the skins of the conductors:

| Quantity | Value |
| :- | :- |
| Joule power in the coil | 27,621 W |
| Joule power in the target | 7,434 W, 21% of the total |
| Magnetic energy, time averaged | 0.23624 J |
| Terminal voltage, peak, mean over `coil_in` | $33.050 + 279.895 i$ V, 281.8 V at 83.3° ahead of the current |
| Resistance, $2 P / I^2$ | 15.58 mΩ, of which the target's is 3.30 mΩ |
| Inductance, $4 W_m / I^2$ | 0.2100 μH, a reactance of 0.1319 Ω |

!media media/hive_time_harmonic_heating.png
       id=heating
       style=width:70%;margin-left:auto;margin-right:auto
       caption=The time-averaged Joule heating density on the surface of the target, on a logarithmic scale,
               beneath the coil (translucent). The current induced in the target is concentrated under the
               turns of the coil, within a skin depth of the top of the block.

### Power Balance id=power-balance

The complex power the source delivers through `coil_in` is

!equation
S = \tfrac{1}{2} \int_\text{coil\_in} V \, \left( -\vec{J} \cdot \vec{n} \right)^* \, \mathrm{d}S
  = P_\text{coil} + P_\text{target} + 2 i \omega W_m,

since there is no electric energy in the eddy current model. With the current density uniform over the
terminal, $S = \tfrac{1}{2} \bar{V} I$, where $\bar{V}$ is the mean of $V$ over `coil_in`. `power_balance.py`
integrates $V$ over the terminal from the ParaView output, giving $\bar{V} = 33.050025 + 279.895065 i$ V, and
compares:

| | From the terminal, $\tfrac{1}{2} \bar{V} I$ | From the fields | Relative difference |
| :- | :- | :- | :- |
| Real power | 35,054.5088 W | $P_\text{coil} + P_\text{target} = $ 35,054.5081 W | $2.1 \times 10^{-8}$ |
| Reactive power | 296,870.7004 var | $2 \omega W_m = $ 296,870.6943 var | $2.1 \times 10^{-8}$ |

The balance holds for the discrete solution as well as the exact one, so it is met to the precision of the
solve, whatever the resolution of the mesh. It ties together everything the solve produces: the current
through the terminals, the potential that drives it, the fields in the vacuum, and the induced current in the
target. The voltage at the centroid of the terminal, which the tests compare, is within 0.02 V of the mean, and
using it in place of $\bar{V}$ gives a balance to $4 \times 10^{-4}$.

### The Gauge id=gauge-results

| | With the gauge | Without the gauge |
| :- | :- | :- |
| `TargetJoulePower`, 1 process | 7433.507737 W | 7433.507732 W |
| `TargetJoulePower`, 2 processes | 7433.507737 W | 7433.507736 W |
| `VacuumVectorPotential`, 1 process | $1.765684 \times 10^{-9}$ | 2.629 |
| `VacuumVectorPotential`, 2 processes | $1.765684 \times 10^{-9}$ | $7.5 \times 10^{-3}$ |

MUMPS still returns a solution of the singular system without the gauge, and the gauge-invariant quantities
are the same to $10^{-9}$. $\vec{A}$, though, is then whatever the factorisation makes of the null space. In the
vacuum it is up to $10^9$ times as large as the gauged $\vec{A}$, and depends on the number of processes. With
the gauge it is unique, and the same on any number of processes to $10^{-10}$. That is what makes $\vec{A}$
itself usable, and what an iterative solver would need: MFEM-MOOSE has none yet for complex problems.

## Mesh Resolution id=resolution

The elements of the mesh are 1.5 mm to 2 mm across at the surfaces of the conductors, two to three skin depths,
so the currents in their skins are not resolved. To measure the error, the same model was solved on meshes
with the same surfaces and vacuum, but with layers of thin prisms grown inward from the surfaces of the
conductors, the first 0.2 to 0.35 skin depths thick. From three layers on, each added layer changed the results
by 0.5% or less; against the five-layer mesh, 2.5 skin depths deep in all and 158,000 elements:

| Quantity | This mesh | Five prism layers | Difference |
| :- | :- | :- | :- |
| Joule power in the coil | 27,621 W | 24,915 W | +10.9% |
| Joule power in the target | 7,434 W | 6,863 W | +8.3% |
| Magnetic energy | 0.23624 J | 0.24559 J | -3.8% |

A straight part of the coil leads, 31 mm long and far from the target, gives an independent check: the
loss per metre in an isolated round wire of the same section is known exactly from the Bessel functions of its
radius over the skin depth. This mesh overestimates it by 5.8%, and the prism meshes by 1.1%, about what
the other lead, carrying the opposite current close by, should add.

The mesh is kept as it is, as the example is a test of the formulation, not a prediction for the facility, and
each way of resolving the skin has a cost:

- Tetrahedra of first order need to be about half a skin depth across in the skin for an error of about 2% (as measured
  on a straight wire of the same radius), which would take millions of elements here. Remeshing with tetrahedra
  1 mm across at the conductor surfaces gave 326,000 elements and no better coil losses, and splitting the
  prisms into tetrahedra made the results worse, the flattened tetrahedra spoiling the Nedelec interpolation.
- Two layers of prisms bring the error to 1% to 2% with only 1.4% more elements, but make the mesh a mix of
  tetrahedra and prisms.
- Second order elements on this mesh need about 42 GB for the direct solver, MUMPS, which MFEM-MOOSE runs only
  in core, when it factorizes the equivalent real system. In complex arithmetic they need about 23 GB, and
  `ComplexAVForm_second_order.i` solves the problem that way, but only with a version of MOOSE whose `MFEMMUMPS`
  has the `complex_arithmetic` option.

## Notes id=notes

The test suite runs the solve on one process and on four, in about 17 s and 9 s, and compares all of the
postprocessors and the terminal voltage, `VacuumVectorPotential` included.

`joule_heating_density` is the heat source for a thermal model of the target. Restricting $\nabla V$ to the
coil, where it means something, would need complex variables on a submesh to be transferable to the parent
mesh, which MFEM-MOOSE does not yet support for complex problems.
