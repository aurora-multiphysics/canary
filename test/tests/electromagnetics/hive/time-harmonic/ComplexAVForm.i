# Time-harmonic A-V induction heating of a solid target by an oval coil, with a
# tree-cotree gauge.
#
# The coil is driven at a single frequency by a sinusoidal current, so every field
# is a complex phasor X(t) = Re(X e^{iωt}). The solve is for the magnetic vector
# potential A everywhere, and an electric potential V in the coil:
#
#   ∇×(ν∇×A) + iωσA + σ∇V = 0     everywhere (σ∇V only in the coil)
#   -∇·(σ∇V + iωσA)        = 0     in the coil
#
# so that E = -∇V - iωA and J = σE. The current in the target is induced alone,
# with no V. Displacement current is neglected: ωε0/σ is of order 1e-12 in the
# conductors, and the free-space wavelength (3 km at 100 kHz) is far larger than
# the geometry.
#
# Without a gauge the system is singular. A gradient ∇ψ can be added to A
# - in the vacuum, where there is no iωσA term, without changing ∇×A, and
# - in the coil, where V can absorb it (A + ∇ψ, V - iωψ leave E unchanged).
# The iωσA term fixes A in the target, which has no V. A tree-cotree gauge on the
# vacuum and coil removes the null space by setting A to zero on the edges of a
# spanning tree there, seeded by the target and by the edges already fixed by the
# essential boundary condition on A.
#
# The gauge changes A in the vacuum and coil, and V inside the coil, but not B, E or
# J, nor any of the reported quantities other than VacuumVectorPotential.
#
# V is defined on the whole mesh, as the mixed bilinear forms that couple A and V
# need both on the same mesh, but it has no equation outside the coil. It is held at
# zero there by an essential constraint on the interior of the vacuum and target,
# and by Dirichlet conditions on the exterior boundary, leaving it free on the coil
# and its surface. On the terminal plane the condition is applied on the faces that
# do not touch the coil (the terminal_plane_insulator sideset, made by
# add_insulator_sideset.py), so V is free on the edges of the coil terminals.
#
# The skin depth is 0.66 mm in the coil and 0.85 mm in the target, against tetrahedra
# 1.5 mm to 2 mm across, so the skin is not resolved: the Joule power is about 10% too
# high in the coil and 8% in the target, and the magnetic energy 4% too low (see the
# documentation). This is a test of the formulation, not a converged solution.
#
# Phasors are peak amplitudes, so the time-averaged Joule power is ½∫σ|E|² and the
# time-averaged magnetic energy is ¼∫ν|B|².

# AC current frequency
freq = 1e5 # Hz
angfreq = '${fparse 2.0*pi*freq}'

# Conductivities
sigma_coil = 5.8e6 # S/m, copper
sigma_target = 3.5e6 # S/m

# Magnetic reluctivity of free space (1/mu0)
nu0 = '${fparse 1.0e7/(4*pi)}'

# Coil drive: a 1500 A rms current, imposed as a uniform current density over the
# coil_in terminal
coil_current = 2121.3 # A, peak
terminal_area = 2.351446e-5 # m^2, area of the coil_in terminal of the mesh
coil_current_density = '${fparse coil_current / terminal_area}'

[Problem]
  type = MFEMProblem
  numeric_type = complex
[]

[Mesh]
  type = MFEMFileMesh
  file = vac_oval_coil_solid_target_coarse_labelled_exterior.e
[]

[FESpaces]
  [H1FESpace]
    type = MFEMScalarFESpace
    fec_type = H1
    fec_order = FIRST
  []
  [HCurlFESpace]
    type = MFEMVectorFESpace
    fec_type = ND
    fec_order = FIRST
  []
  [HDivFESpace]
    type = MFEMVectorFESpace
    fec_type = RT
    fec_order = CONSTANT
  []
  [L2FESpace]
    type = MFEMScalarFESpace
    fec_type = L2
    fec_order = CONSTANT
  []
[]

[Variables]
  [a_field] # Magnetic vector potential
    type = MFEMComplexVariable
    fespace = HCurlFESpace
  []
  [electric_potential] # Electric potential, solved for in the coil only
    type = MFEMComplexVariable
    fespace = H1FESpace
  []
[]

[AuxVariables]
  [grad_v]
    type = MFEMComplexVariable
    fespace = HCurlFESpace
  []
  [e_field] # Electric field E = -∇V - iωA
    type = MFEMComplexVariable
    fespace = HCurlFESpace
  []
  [b_field] # Magnetic flux density B = ∇×A
    type = MFEMComplexVariable
    fespace = HDivFESpace
  []
  [target_joule_heating_density] # ½σ|E|² with the conductivity of the target
    type = MFEMComplexVariable
    fespace = L2FESpace
  []
[]

[FunctorMaterials]
  [vacuum]
    type = MFEMGenericFunctorMaterial
    prop_names = 'sigma omega_sigma'
    prop_values = '0.0 0.0'
    block = 'vacuum_region'
  []
  [coil]
    type = MFEMGenericFunctorMaterial
    prop_names = 'sigma omega_sigma'
    prop_values = '${sigma_coil} ${fparse angfreq*sigma_coil}'
    block = 'coil'
  []
  [target]
    type = MFEMGenericFunctorMaterial
    prop_names = 'sigma omega_sigma'
    prop_values = '${sigma_target} ${fparse angfreq*sigma_target}'
    block = 'target'
  []
  [reluctivity]
    type = MFEMGenericFunctorMaterial
    prop_names = 'nu half_nu'
    prop_values = '${nu0} ${fparse nu0/2}'
  []
[]

[BCs]
  # Drive the coil by its current. To fix the voltage of coil_in instead, swap
  # coil_current for coil_voltage.
  active = 'tangential_a coil_ground coil_current insulator_potential'
  [tangential_a] # n×A = 0, so B·n = 0
    type = MFEMComplexVectorTangentialDirichletBC
    variable = a_field
    boundary = 'coil_in coil_out terminal_plane exterior'
  []
  [coil_ground]
    type = MFEMComplexScalarDirichletBC
    variable = electric_potential
    boundary = 'coil_out'
  []
  [coil_voltage] # Inactive alternative to coil_current
    type = MFEMComplexScalarDirichletBC
    variable = electric_potential
    boundary = 'coil_in'
    coefficient_real = 33.0 # V
    coefficient_imag = 280.0 # V
  []
  [coil_current] # Current density flowing in through coil_in, in phase with the drive
    type = MFEMComplexIntegratedBC
    variable = electric_potential
    boundary = 'coil_in'
    [RealComponent]
      type = MFEMBoundaryIntegratedBC
      coefficient = '${coil_current_density}'
    []
    [ImagComponent] # Required: MFEMComplexIntegratedBC does not allow it to be left out
      type = MFEMBoundaryIntegratedBC
      coefficient = 0.0
    []
  []
  [insulator_potential] # V = 0 on the boundary away from the coil
    type = MFEMComplexScalarDirichletBC
    variable = electric_potential
    boundary = 'exterior terminal_plane_insulator'
  []
[]

[Constraints]
  [tree_cotree_gauge]
    type = MFEMComplexTreeCotreeGaugeEssentialConstraint
    variable = a_field
    block = 'vacuum_region coil'
  []
  [insulator_potential] # V = 0 inside the vacuum and target, but not on the coil surface
    type = MFEMComplexScalarEssentialConstraint
    variable = electric_potential
    block = 'vacuum_region target'
    constrain_subdomain_boundary = false
  []
[]

[Kernels]
  [ν∇×A,∇×A']
    type = MFEMComplexKernel
    variable = a_field
    [RealComponent]
      type = MFEMCurlCurlKernel
      coefficient = nu
    []
  []
  [iωσA,A']
    type = MFEMComplexKernel
    variable = a_field
    block = 'coil target'
    [ImagComponent]
      type = MFEMVectorFEMassKernel
      coefficient = omega_sigma
    []
  []
  [σ∇V,A']
    type = MFEMMixedSesquilinearFormKernel
    trial_variable = electric_potential
    variable = a_field
    block = 'coil'
    [RealComponent]
      type = MFEMMixedVectorGradientKernel
      coefficient = sigma
    []
  []
  [σ∇V,∇V']
    type = MFEMComplexKernel
    variable = electric_potential
    block = 'coil'
    [RealComponent]
      type = MFEMDiffusionKernel
      coefficient = sigma
    []
  []
  [iωσA,∇V']
    type = MFEMMixedSesquilinearFormKernel
    trial_variable = a_field
    variable = electric_potential
    block = 'coil'
    [ImagComponent]
      type = MFEMMixedVectorGradientKernel
      coefficient = omega_sigma
      transpose = true
    []
  []
[]

[Solvers]
  [main]
    type = MFEMMUMPS
  []
[]

[Executioner]
  type = MFEMSteady
  device = cpu
[]

[AuxKernels]
  [∇×A]
    type = MFEMComplexCurlAux
    variable = b_field
    source = a_field
  []
  [∇V]
    type = MFEMComplexGradAux
    variable = grad_v
    source = electric_potential
  []
  [-∇V-iωA]
    type = MFEMComplexSumAux
    variable = e_field
    source_variables = 'grad_v a_field'
    scale_factors_real = '-1.0 0.0'
    scale_factors_imag = '0.0 -${angfreq}'
  []
  [½σE·E*]
    type = MFEMComplexInnerProductAux
    variable = target_joule_heating_density
    first_source_vec = e_field
    second_source_vec = e_field
    scale_factor_real = '${fparse sigma_target/2}'
  []
[]

[Postprocessors]
  # Time-averaged Joule power, ½∫σ|E|²
  [TargetJoulePower]
    type = MFEMComplexVectorPeriodAveragedPostprocessor
    primal_variable = e_field
    dual_variable = e_field
    coefficient = sigma
    block = 'target'
  []
  [CoilJoulePower]
    type = MFEMComplexVectorPeriodAveragedPostprocessor
    primal_variable = e_field
    dual_variable = e_field
    coefficient = sigma
    block = 'coil'
  []
  # Time-averaged magnetic energy, ¼∫ν|B|² (the postprocessor includes the ½ of the
  # period average, so the coefficient is ν/2)
  [MagneticEnergy]
    type = MFEMComplexVectorPeriodAveragedPostprocessor
    primal_variable = b_field
    dual_variable = b_field
    coefficient = half_nu
  []
  # ½∫|A|² over the vacuum. Unlike the quantities above it depends on the gauge, and
  # is well defined only because the gauge fixes A uniquely, with a spanning tree
  # that does not depend on the partitioning of the mesh. Without the gauge it is
  # whatever the solver makes of the null space.
  [VacuumVectorPotential]
    type = MFEMComplexVectorPeriodAveragedPostprocessor
    primal_variable = a_field
    dual_variable = a_field
    block = 'vacuum_region'
  []
[]

[VectorPostprocessors]
  # Voltage of the coil_in terminal relative to the grounded coil_out, at the
  # centroid of coil_in
  [terminal_voltage]
    type = MFEMComplexVariablePointValueSampler
    variables = electric_potential
    points = '-0.01602647 -0.01906249 0.07466898'
  []
[]

[Outputs]
  [ParaViewDataCollection]
    type = MFEMParaViewDataCollection
    file_base = OutputData/HIVETimeHarmonic
  []
  [ReportedPostprocessors]
    type = CSV
    file_base = OutputData/HIVETimeHarmonicCSV
  []
[]
