#!/usr/bin/env pvbatch
"""Render the Joule heating of the HIVE time-harmonic example.

Run ComplexAVForm.i with its ParaView output enabled (the default), then

    pvbatch plot_hive_heating.py [OutputData/HIVETimeHarmonic] [output.png]

It draws the time-averaged Joule heating density on the surface of the target, on a
logarithmic scale, beneath the coil.
"""

import glob
import os
import sys

from paraview.simple import (
    Calculator,
    ColorBy,
    CreateView,
    ExtractSurface,
    GetColorTransferFunction,
    GetScalarBar,
    PVDReader,
    Render,
    SaveScreenshot,
    Show,
    Threshold,
)

COIL, TARGET = 1, 2  # mesh block attributes

here = os.path.dirname(os.path.abspath(__file__))
data = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "OutputData", "HIVETimeHarmonic")
image = sys.argv[2] if len(sys.argv) > 2 else os.path.join(here, "..", "..", "..", "..", "..", "doc", "content", "media", "hive_time_harmonic_heating.png")

reader = PVDReader(FileName=glob.glob(os.path.join(data, "Run0", "*.pvd"))[0])
reader.UpdatePipeline(reader.TimestepValues[-1])


def block(attribute):
    region = Threshold(Input=reader, Scalars=["CELLS", "attribute"])
    region.LowerThreshold = region.UpperThreshold = attribute
    return ExtractSurface(Input=region)


view = CreateView("RenderView")
view.ViewSize = [1400, 1000]
view.ViewTime = reader.TimestepValues[-1]  # the solution; the first step is the initial state
view.OrientationAxesVisibility = 0
view.Background = [1, 1, 1]
view.UseColorPaletteForBackground = 0

log_heating = Calculator(Input=block(TARGET), ResultArrayName="log_heating")
log_heating.Function = "log10(max(target_joule_heating_density_real, 1))"
target = Show(log_heating, view)
ColorBy(target, ("POINTS", "log_heating"))
heating = GetColorTransferFunction("log_heating")
heating.ApplyPreset("Inferno (matplotlib)", True)
heating.AutomaticRescaleRangeMode = "Never"
heating.RescaleTransferFunction(6.0, 11.0)
bar = GetScalarBar(heating, view)
bar.Title = "log10 of Joule heating density (W/m³)"
bar.RangeLabelFormat = "%-#.0f"
bar.LabelFormat = "%-#.0f"
bar.AddRangeLabels = 0
bar.ComponentTitle = ""
bar.TitleColor = bar.LabelColor = [0, 0, 0]
bar.TitleFontSize = bar.LabelFontSize = 20
bar.WindowLocation = "Any Location"
bar.Orientation = "Horizontal"
bar.Position = [0.25, 0.04]
bar.ScalarBarLength = 0.5
target.SetScalarBarVisibility(view, True)

coil = Show(block(COIL), view)
coil.ColorArrayName = ["POINTS", ""]
coil.AmbientColor = coil.DiffuseColor = [0.85, 0.55, 0.3]
coil.Opacity = 0.25

view.CameraPosition = [0.09, -0.13, 0.23]
view.CameraFocalPoint = [0.0, 0.0, 0.015]
view.CameraViewUp = [0, 0, 1]
view.CameraViewAngle = 19
Render(view)
SaveScreenshot(image, view, ImageResolution=view.ViewSize, TransparentBackground=0)
print(f"Wrote {image}")
