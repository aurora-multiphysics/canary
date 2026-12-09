# MFEM Example 0

A MOOSE reproduction of MFEM's parallel
[Example 0](https://github.com/mfem/mfem/blob/master/examples/ex0p.cpp) (`ex0p`), the most basic
MFEM example. It solves the Poisson problem

!equation
-\nabla^2 u = 1

with $u = 0$ on the boundary of MFEM's two-dimensional `star.mesh`, refined once in parallel, using
first-order $H^1$ elements. Each step of `ex0p` maps onto one object in the input:

| Object | MFEM input | MOOSE input |
| :- | :- | :- |
| Mesh | `ParMesh` with one `UniformRefinement()` | [MFEMFileMesh] with `parallel_refine = 1` |
| FE Collection/Space | `H1_FECollection` of order 1 | [MFEMScalarFESpace] with `fec_type = H1` |
| Dirichlet BCs | `GetBoundaryTrueDofs()` with `x = 0` | [MFEMScalarDirichletBC], on all boundaries by default |
| Diffusion Integrator | `DiffusionIntegrator` | [MFEMDiffusionKernel] |
| Domain LF Integrator | `DomainLFIntegrator` with coefficient 1 | [MFEMDomainLFKernel] |
| CG Solver | `CGSolver` preconditioned by `HypreBoomerAMG` | [MFEMCGSolver] preconditioned by [MFEMHypreBoomerAMG] |

The regression test uses [MFEML2Error] to evaluate the solution's $L^2$ norm and compares it with the
reference value from the reference ex0p output.

!listing canary/test/tests/mfem/ex0p/ex0p.i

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
