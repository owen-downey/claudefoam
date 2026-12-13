#!/usr/bin/env pvpython
"""ParaView renderings for propeller_mrf_sliding (cfd-post-arbitrary step 3: final plotting pass only).

  pvpython render.py mrf  <case_dir> <out_dir>               static views of the converged MRF solution
  pvpython render.py anim <case_dir> <frame_dir> [t0 [part nparts]]   one PNG per written time >= t0 (sliding mesh)
      part/nparts: this process renders frames i with i % nparts == part (frame numbering stays global), so
      nparts processes can run side by side: ~/.claude/skills/cfd-post-arbitrary/scripts/pvbatch_parallel.sh

Streamlines are INSTANTANEOUS streamlines of the absolute velocity (not pathlines/streaklines), traced in each
frame's field. p is kinematic (p/rho) in the solver; it is shown here as gauge pressure in Pa (x rho = 1.2).
"""
import glob, os, sys
from paraview.simple import *

mode, case, out = sys.argv[1], os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3])
t0 = float(sys.argv[4]) if len(sys.argv) > 4 else None
part, nparts = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 else (0, 1)
os.makedirs(out, exist_ok=True)
RHO, UINF = 1.2, 10.0
foam = glob.glob(os.path.join(case, '*.foam'))[0]
W, H = 1600, 900

rdr = OpenFOAMReader(FileName=foam)
rdr.CaseType = 'Decomposed Case' if os.environ.get('RENDER_DECOMPOSED') else 'Reconstructed Case'
rdr.MeshRegions = ['internalMesh', 'patch/propeller']
rdr.CellArrays = ['p', 'U']
rdr.SkipZeroTime = 0
rdr.Createcelltopointfiltereddata = 1
rdr.UpdatePipelineInformation()
times = list(rdr.TimestepValues) if rdr.TimestepValues else [0.0]

# blocks: internal mesh and propeller wall
fluid = ExtractBlock(Input=rdr); fluid.Selectors = ['/Root/internalMesh']
wall = ExtractBlock(Input=rdr); wall.Selectors = ['/Root/boundary/propeller']
fluidM = MergeBlocks(Input=fluid); wallM = MergeBlocks(Input=wall)
pPa = Calculator(Input=wallM, ResultArrayName='p_Pa', Function=f'p*{RHO}')

# instantaneous streamlines seeded on a disc upstream of the rotor (r <= 0.26 m)
# A non-conformal (sliding) interface appears to ParaView as two coincident boundary patches
# (nonCouple1/2), i.e. two disconnected volumes: StreamTracer stops at the rotating-zone cylinder.
# For the sliding case, trace on a uniform resample of the field instead (5 mm spacing).
if mode == 'anim':
    traceIn = ResampleToImage(Input=fluidM); traceIn.UseInputBounds = 0
    traceIn.SamplingBounds = [-0.30, 1.30, -0.35, 0.35, -0.35, 0.35]
    traceIn.SamplingDimensions = [321, 141, 141]
else:
    traceIn = fluidM
seedsrc = 'Point Cloud'
st = StreamTracer(Input=traceIn, SeedType=seedsrc)
st.Vectors = ['POINTS', 'U']
st.SeedType.Center = [-0.25, 0.0, 0.0]
st.SeedType.Radius = 0.24
st.SeedType.NumberOfPoints = 120
st.MaximumStreamlineLength = 2.0
st.IntegrationDirection = 'FORWARD'
st.MaximumSteps = 4000
tubes = Tube(Input=st); tubes.Radius = 0.0022; tubes.NumberofSides = 8

# plane through the axis (z = 0), clipped to a window around the rotor
sl = Slice(Input=fluidM); sl.SliceType = 'Plane'; sl.SliceType.Origin = [0, 0, 0]; sl.SliceType.Normal = [0, 0, 1]
slc = Clip(Input=sl); slc.ClipType = 'Box'; slc.ClipType.Position = [-0.4, -0.45, -0.1]
slc.ClipType.Length = [1.8, 0.9, 0.2]; slc.Invert = 1
umag = Calculator(Input=slc, ResultArrayName='Umag', Function='mag(U)')

# vortex cores: Q-criterion iso-surface
grad = Gradient(Input=fluidM); grad.ScalarArray = ['POINTS', 'U']; grad.ComputeQCriterion = 1
grad.QCriterionArrayName = 'Qcrit'
qiso = Contour(Input=grad, ContourBy=['POINTS', 'Qcrit'], Isosurfaces=[30000.0])
qclip = Clip(Input=qiso); qclip.ClipType = 'Box'; qclip.ClipType.Position = [-0.3, -0.45, -0.45]
qclip.ClipType.Length = [1.6, 0.9, 0.9]; qclip.Invert = 1

view = CreateView('RenderView'); view.ViewSize = [W, H]
view.Background = [1, 1, 1]
try:
    view.UseColorPaletteForBackground = 0
except AttributeError:
    pass
view.OrientationAxesVisibility = 1
view.EnableRenderOnInteraction = 0

def lut(name, preset, rng, title):
    l = GetColorTransferFunction(name); l.ApplyPreset(preset, True); l.RescaleTransferFunction(*rng)
    l.AutomaticRescaleRangeMode = 'Never'
    bar = GetScalarBar(l, view); bar.Title = title; bar.ComponentTitle = ''
    bar.TitleColor = [0.1, 0.1, 0.1]; bar.LabelColor = [0.25, 0.25, 0.25]; bar.TitleFontSize = 14; bar.LabelFontSize = 12
    bar.ScalarBarLength = 0.28
    return l, bar

lutU, barU = lut('U', 'Viridis (matplotlib)', (4, 20), 'streamline speed [m/s]')
lutP, barP = lut('p_Pa', 'Cool to Warm', (-900, 900), 'blade p [Pa gauge]')
lutS, barS = lut('Umag', 'Grayscale', (4, 18), 'slice speed [m/s]')
lutS.ApplyPreset('Blues', True); lutS.RescaleTransferFunction(6, 16)

dW = Show(pPa, view); ColorBy(dW, ('POINTS', 'p_Pa')); dW.LookupTable = lutP; dW.SetScalarBarVisibility(view, True)
dT = Show(tubes, view); ColorBy(dT, ('POINTS', 'U', 'Magnitude')); dT.LookupTable = lutU; dT.SetScalarBarVisibility(view, True)
dS = Show(umag, view); ColorBy(dS, ('POINTS', 'Umag')); dS.LookupTable = lutS; dS.Opacity = 0.85
dS.SetScalarBarVisibility(view, True)
dQ = Show(qclip, view); dQ.ColorArrayName = ['POINTS', '']; dQ.DiffuseColor = [0.93, 0.45, 0.19]; dQ.Opacity = 0.35
for l_, r_ in ((lutU, (4, 20)), (lutP, (-900, 900)), (lutS, (6, 16))):
    l_.AutomaticRescaleRangeMode = 'Never'; l_.RescaleTransferFunction(*r_)
Render(view)   # first render resets the camera: do it before placing the camera
barP.WindowLocation = 'Any Location'; barP.Position = [0.89, 0.55]
barU.WindowLocation = 'Any Location'; barU.Position = [0.89, 0.12]
barS.WindowLocation = 'Any Location'; barS.Position = [0.80, 0.12]

txt = Text(); dTxt = Show(txt, view); dTxt.FontSize = 16; dTxt.Color = [0.1, 0.1, 0.1]
dTxt.WindowLocation = 'Upper Left Corner'


def cam_iso():
    view.CameraPosition = [-0.95, 0.62, 1.05]; view.CameraFocalPoint = [0.38, 0.0, 0.0]
    view.CameraViewUp = [0.25, 1, -0.2]; view.CameraParallelProjection = 0; view.CameraViewAngle = 30


def cam_side():
    view.CameraPosition = [0.45, 0.0, 2.0]; view.CameraFocalPoint = [0.45, 0, 0]; view.CameraViewUp = [0, 1, 0]
    view.CameraParallelProjection = 0; view.CameraViewAngle = 30


def setup(kind):
    """iso: streamlines + Q + blade.  side: z=0 slice + Q + blade."""
    iso = kind == 'iso'
    (Show if iso else Hide)(tubes, view); barU.Visibility = int(iso)
    (Hide if iso else Show)(umag, view); barS.Visibility = int(not iso)
    Show(qclip, view); Show(pPa, view); barP.Visibility = 1
    (cam_iso if iso else cam_side)()


def save(name):
    Render(view); SaveScreenshot(os.path.join(out, name), view, ImageResolution=[W, H])
    print('wrote', os.path.join(out, name), flush=True)


CAP = {'iso': 'instantaneous streamlines of absolute velocity seeded upstream (coloured by speed),\n'
              'Q = 3e4 1/s^2 vortex iso-surface (orange), blade gauge pressure',
       'side': 'axial plane z = 0 (flow speed), Q = 3e4 1/s^2 vortex iso-surface (orange), blade gauge pressure'}

if mode == 'mrf':
    t = times[-1]; view.ViewTime = t
    for kind, name in (('iso', 'mrf_streamlines_iso.png'), ('side', 'mrf_slice_side.png')):
        setup(kind)
        txt.Text = f'Steady MRF (frozen rotor), iteration {t:g}. 10 m/s, 2000 rpm\n' + CAP[kind]
        save(name)
    Hide(tubes, view); Hide(umag, view); Hide(qclip, view)
    barU.Visibility = 0; barS.Visibility = 0
    lutP.AutomaticRescaleRangeMode = 'Never'; lutP.RescaleTransferFunction(-1000, 1000)
    txt.Text = f'Steady MRF, iteration {t:g}: blade gauge pressure, view from upstream (suction sides)'
    view.CameraPosition = [-0.9, 0, 0]; view.CameraFocalPoint = [0, 0, 0]; view.CameraViewUp = [0, 1, 0]
    save('mrf_blade_pressure_upstream.png')
    txt.Text = f'Steady MRF, iteration {t:g}: blade gauge pressure, view from downstream (pressure sides)'
    view.CameraPosition = [0.9, 0, 0]
    save('mrf_blade_pressure_downstream.png')
elif mode == 'anim':
    sel = [t for t in times if t0 is None or t >= t0 - 1e-9]
    for kind in ('iso', 'side'):
        setup(kind)
        for i, t in enumerate(sel):
            if i % nparts != part:
                continue
            view.ViewTime = t
            deg = (t - sel[0]) * 2000 / 60 * 360
            txt.Text = (f'Sliding mesh (transient), t = {t*1000:7.2f} ms, rotor angle +{deg:3.0f} deg, frame {i+1}/{len(sel)}. '
                        f'10 m/s, 2000 rpm\n' + CAP[kind])
            save(f'{kind}_{i:04d}.png')
