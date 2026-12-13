# SPDX-License-Identifier: MIT OR Apache-2.0
"""Run via a Python interpreter that can import FreeCAD and FreeCADGui."""
import os
import sys
import traceback
import FreeCAD as app
import FreeCADGui as gui

def check():
    gui.showMainWindow()
    from pathlib import Path
    import json
    wb = Path(app.getUserAppDataDir()) / 'Mod' / 'GenerativeEngineering'
    sys.path.insert(0, str(wb))
    assert 'GenerativeEngineeringPublic' in gui.listWorkbenches()
    gui.activateWorkbench('GenerativeEngineeringPublic')
    import engineering as ge
    import freecad_bridge as backend
    import Part
    doc=app.newDocument()
    block=doc.addObject("Part::Feature","Calibration")
    block.Shape=Part.makeBox(4,5,6)
    doc.recompute()
    for face in ["Face1","Face2"]:
        gui.Selection.addSelection(block,face)
    assert abs(abs(ge.gap())-4)<1e-9
    gui.Selection.clearSelection()
    fixed=doc.addObject("Part::Feature","Fixed")
    fixed.Shape=Part.makeBox(4,5,1,app.Vector(0,0,8))
    doc.recompute()
    gui.Selection.addSelection(block)
    gui.Selection.addSelection(fixed)
    assert ge.travel()==[i/2 for i in range(5,18)]
    margins=ge.tolerance()
    assert abs(margins[0][1]-1.9)<1e-8 and margins[12][2]
    gui.Selection.clearSelection()
    app.closeDocument(doc.Name)
    for solid in (False, True):
        obj = ge.sample(solid)
        obj.Iterations = 3
        obj.Config = json.dumps(ge.config(obj))
        events = []
        values = backend.run(obj.Config, lambda msg: events.append(msg) is None)
        assert len(values) == obj.Nx * obj.Ny * obj.Nz
        obj.Result = events[-1]
        gui.Selection.clearSelection()
        gui.Selection.addSelection(obj)
        ge.surface()
        obj.Document.recompute()
        mesh = obj.Document.Reconstruction.Mesh
        print(app.Version()[:3], solid, len(events), mesh.CountFacets, mesh.isSolid(), file=sys.__stdout__, flush=True)
        assert mesh.CountFacets and mesh.isSolid()
        app.closeDocument(obj.Document.Name)
try:
    check()
except BaseException:
    traceback.print_exc()
    os._exit(1)
os._exit(0)
