# Time-harmonic A-V induction heating of a solid target by an oval coil, with a
# tree-cotree gauge, at first order. The problem is set out in ComplexAVForm_base.i,
# which this input includes; ComplexAVForm_second_order.i solves it at second order.
#
# The skin depth is 0.66 mm in the coil and 0.85 mm in the target, against tetrahedra
# 1.5 mm to 2 mm across, so the skin is not resolved: the Joule power is about 10% too
# high in the coil and 8% in the target, and the magnetic energy 4% too low (see the
# documentation). This is a test of the formulation, not a converged solution.

!include ComplexAVForm_base.i

[FESpaces]
  [H1FESpace]
    fec_order = FIRST
  []
  [HCurlFESpace]
    fec_order = FIRST
  []
  [HDivFESpace]
    fec_order = CONSTANT
  []
  [L2FESpace]
    fec_order = CONSTANT
  []
[]

[Outputs]
  [ParaViewDataCollection]
    file_base = OutputData/HIVETimeHarmonic
  []
  [ReportedPostprocessors]
    file_base = OutputData/HIVETimeHarmonicCSV
  []
[]
