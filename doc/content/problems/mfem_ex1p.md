# MFEM Example 1

A MOOSE reproduction of MFEM's parallel
[Example 1](https://github.com/mfem/mfem/blob/master/examples/ex1p.cpp) (`ex1p`). It solves the
Poisson problem

!equation
-\nabla^2 u = 1

with $u = 0$ on the external boundary of MFEM's two-dimensional `star.mesh`, using first-order $H^1$
elements. The mesh is refined uniformly in serial as many times as keeps it at or under 10,000
elements, which is four times for the 20 elements of `star.mesh`, and then twice more in parallel,
giving 82,561 unknowns. Each step of `ex1p` maps onto one object in the input:

| Object | MFEM input | MOOSE input |
| :- | :- | :- |
| Mesh | Four serial and two parallel `UniformRefinement()` calls | [MFEMFileMesh] with `serial_refine = 4` and `parallel_refine = 2` |
| FE Collection/Space | `H1_FECollection` of order 1 | [MFEMScalarFESpace] with `fec_type = H1` |
| Dirichlet BCs | `MarkExternalBoundaries()` with `x = 0` | [MFEMScalarDirichletBC], on all boundaries by default |
| Diffusion Integrator | `DiffusionIntegrator` | [MFEMDiffusionKernel] |
| Domain LF Integrator | `DomainLFIntegrator` with coefficient 1 | [MFEMDomainLFKernel] |
| CG Solver | `CGSolver` preconditioned by `HypreBoomerAMG` | [MFEMCGSolver] preconditioned by [MFEMHypreBoomerAMG] |

The MFEM example calculates how many times to refine the mesh in serial and sets $u = 0$ on
external boundaries. The MOOSE input sets `serial_refine = 4` in `[Mesh]` and applies $u = 0$ to
all mesh boundaries by default. This default behaviour works for `star.mesh` because all its
boundaries are external. For a different mesh, check `serial_refine` and use `boundary` in `[BCs]`
if you need to limit where the condition applies.

The regression test uses [MFEML2Error] to evaluate the solution's $L^2$ norm and compares it with the
reference value from the ex0p output. When run with `OMP_NUM_THREADS=1`, `ex1p` also takes the
same number of conjugate gradient solver steps and report the same residual at each step.

!listing canary/test/tests/mfem/ex1p/ex1p.i

## Kernel Parameters id=parameters

The table below is generated from the `moose_test` executable in `MOOSE_DIR`, so it always matches
the MOOSE revision Canary is tested against.

!syntax parameters /Kernels/MFEMDiffusionKernel

[MFEMFileMesh]: https://mooseframework.inl.gov/source/mfem/mesh/MFEMFileMesh.html

[MFEMScalarFESpace]: https://mooseframework.inl.gov/source/mfem/fespaces/MFEMScalarFESpace.html

[MFEMScalarDirichletBC]: https://mooseframework.inl.gov/source/mfem/bcs/MFEMScalarDirichletBC.html

[MFEMDiffusionKernel]: https://mooseframework.inl.gov/source/mfem/kernels/MFEMDiffusionKernel.html

[MFEMDomainLFKernel]: https://mooseframework.inl.gov/source/mfem/kernels/MFEMDomainLFKernel.html

[MFEMCGSolver]: https://mooseframework.inl.gov/source/mfem/solvers/MFEMCGSolver.html

[MFEMHypreBoomerAMG]: https://mooseframework.inl.gov/source/mfem/solvers/MFEMHypreBoomerAMG.html

[MFEML2Error]: https://mooseframework.inl.gov/source/mfem/postprocessors/MFEML2Error.html
