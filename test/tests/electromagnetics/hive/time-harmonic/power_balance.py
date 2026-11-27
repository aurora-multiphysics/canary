#!/usr/bin/env pvbatch
"""Check the balance of complex power at the coil terminal of the HIVE example.

Run ComplexAVForm.i with its ParaView output enabled (the default), then

    pvbatch power_balance.py [OutputData] [HIVETimeHarmonic]

where the second argument is the file base of the ParaView output, and the CSV output is
that followed by CSV, so HIVETimeHarmonicSecondOrder checks ComplexAVForm_second_order.i.

The source delivers S = ½ V̄ I through coil_in, where V̄ is the mean of the electric
potential over the terminal and I the current, as the current density is uniform there.
In the eddy current model S = P + 2iωW, with P the Joule power and W the magnetic
energy. This compares the two, taking V̄ from the ParaView output and P and W from the
postprocessors.
"""

import csv
import glob
import math
import os
import sys

import numpy as np
from paraview import servermanager
from paraview.simple import Calculator, ExtractSurface, IntegrateVariables, PVDReader, Threshold
from vtk.numpy_interface import dataset_adapter as dsa

COIL = 1  # mesh block attribute
CURRENT = 2121.3  # A, peak
OMEGA = 2 * math.pi * 1e5  # rad/s
# The plane of the coil_in terminal, through its centroid, and its size
CENTROID = np.array([-0.01602647, -0.01906249, 0.07466898])
NORMAL = np.array([0.10137235, 0.03867984, 0.99409633])
RADIUS = 5e-3  # m, a little more than the terminal; coil_out is 50 mm away

here = os.path.dirname(os.path.abspath(__file__))
output = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "OutputData")
base = sys.argv[2] if len(sys.argv) > 2 else "HIVETimeHarmonic"

with open(os.path.join(output, f"{base}CSV.csv")) as f:
    pps = list(csv.DictReader(f))[-1]
power = float(pps["CoilJoulePower"]) + float(pps["TargetJoulePower"])
reactive = 2 * OMEGA * float(pps["MagneticEnergy"])

reader = PVDReader(FileName=glob.glob(os.path.join(output, base, "Run0", "*.pvd"))[0])
time = reader.TimestepValues[-1]
coil = Threshold(Input=reader, Scalars=["CELLS", "attribute"])
coil.LowerThreshold = coil.UpperThreshold = COIL

# Mark the points of the coil surface on the terminal, and keep the faces made only of them
on_terminal = Calculator(Input=ExtractSurface(Input=coil), ResultArrayName="on_terminal")
c, n = CENTROID, NORMAL
distance = f"abs({n[0]}*(coordsX-({c[0]})) + {n[1]}*(coordsY-({c[1]})) + {n[2]}*(coordsZ-({c[2]})))"
radius = f"sqrt((coordsX-({c[0]}))^2 + (coordsY-({c[1]}))^2 + (coordsZ-({c[2]}))^2)"
on_terminal.Function = f"({distance} < 1e-7) * ({radius} < {RADIUS})"
terminal = Threshold(Input=on_terminal, Scalars=["POINTS", "on_terminal"])
terminal.LowerThreshold, terminal.UpperThreshold = 0.5, 1.5
terminal.ThresholdMethod = "Between"
terminal.AllScalars = 1  # every point of a face, not just one

integral = IntegrateVariables(Input=terminal)
integral.UpdatePipeline(time)
data = dsa.WrapDataObject(servermanager.Fetch(integral))
area = data.CellData["Area"][0]
mean_v = complex(
    data.PointData["electric_potential_real"][0], data.PointData["electric_potential_imag"][0]
) / area
source = 0.5 * mean_v * CURRENT

print(f"Terminal area            {area:.6e} m^2")
print(f"Mean terminal voltage    {mean_v.real:.6f} + {mean_v.imag:.6f}i V")
print(f"Real power      ½ Re(V̄I) {source.real:14.4f} W    P_coil + P_target {power:14.4f} W"
      f"    relative difference {(source.real - power) / power:.1e}")
print(f"Reactive power  ½ Im(V̄I) {source.imag:14.4f} var  2ωW_m             {reactive:14.4f} var"
      f"  relative difference {(source.imag - reactive) / reactive:.1e}")
