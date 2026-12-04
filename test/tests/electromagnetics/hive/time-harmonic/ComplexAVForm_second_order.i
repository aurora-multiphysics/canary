# Time-harmonic A-V induction heating of a solid target by an oval coil, with a
# tree-cotree gauge, at second order. The problem is set out in ComplexAVForm_base.i,
# which this input includes, as does the first order version, ComplexAVForm.i.
#
# The skin depth is 0.66 mm in the coil and 0.85 mm in the target, against tetrahedra
# 1.5 mm to 2 mm across. At first order the Joule power is about 10% too high in the
# coil and 8% in the target. At second order it is within 2% in both, against the
# same reference (see the documentation). The magnetic energy comes out 6% above the
# reference, but the reference is of first order on the same vacuum mesh, so its
# energy is probably low itself.
#
# Besides the orders of the spaces, this input differs from the first order one in:
#
# - The vacuum_leak kernel. At second order V has a degree of freedom on each edge,
#   and the edges of the terminal plane running out from the rims of coil_in and
#   coil_out are reached by neither the insulator_potential constraint, which leaves
#   out the exterior boundary, nor the insulator_potential condition, since every face
#   holding them touches the coil. Those 48 degrees of freedom would have no equation,
#   and the system would be singular. The kernel gives them one, with a vanishing
#   conductivity for V in the vacuum. It has to be tiny: V falls by hundreds of volts
#   across one element all over the coil surface, so at 1 S/m the leak would carry
#   about as much current as the coil. At 1e-6 S/m it changes the results by about
#   1e-9. It is a workaround until the constraint can be told to leave out only the
#   interfaces with other subdomains, not the exterior boundary.
#
# - MUMPS factorizes the system in complex arithmetic, rather than as the equivalent
#   real system of twice the size, which halves its memory. This needs MOOSE with
#   the complex_arithmetic option of MFEMMUMPS.
#
# - The ParaView output is written as quadratic Lagrange cells, so the fields are
#   kept at second order rather than sampled at the vertices. Reading it needs
#   ParaView 5.5 or later. ParaView integrates such cells as if they were linear,
#   which overstated the power in joule_heating_density, as it was before its L2
#   projection, by 30%: take integrals from the postprocessors instead.
#
# - Output goes to OutputData/HIVETimeHarmonicSecondOrder and
#   OutputData/HIVETimeHarmonicSecondOrderCSV, so as not to overwrite the first order
#   results.
#
#   moose_test-opt -i ComplexAVForm_second_order.i
#   pvbatch power_balance.py OutputData HIVETimeHarmonicSecondOrder
#   pvbatch plot_hive_heating.py OutputData/HIVETimeHarmonicSecondOrder heating.png

!include ComplexAVForm_base.i

[FESpaces]
  [H1FESpace]
    fec_order = SECOND
  []
  [HCurlFESpace]
    fec_order = SECOND
  []
  [HDivFESpace]
    fec_order = FIRST # B = ∇×A of A of second order
  []
  [L2FESpace]
    fec_order = SECOND # ½σ|E|², quadratic in each element
  []
[]

[Kernels]
  [vacuum_leak] # Gives V an equation on the terminal plane edges no constraint reaches
    type = MFEMComplexKernel
    variable = electric_potential
    block = 'vacuum_region'
    [RealComponent]
      type = MFEMDiffusionKernel
      coefficient = 1e-6 # S/m
    []
  []
[]

[Solvers]
  [main]
    complex_arithmetic = true
  []
[]

[Outputs]
  [ParaViewDataCollection]
    file_base = OutputData/HIVETimeHarmonicSecondOrder
    high_order_output = true
    refinements = 1 # quadratic Lagrange cells
  []
  [ReportedPostprocessors]
    file_base = OutputData/HIVETimeHarmonicSecondOrderCSV
  []
[]
