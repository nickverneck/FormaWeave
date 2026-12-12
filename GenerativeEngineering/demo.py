# SPDX-License-Identifier: MIT OR Apache-2.0
"""Generate example documents in memory without distributing CAD files."""
import FreeCAD as App
import Part
import engineering


def beam(solid=False):
    document = App.newDocument("Beam3D" if solid else "Beam2D")
    import FreeCADGui as Gui
    Gui.Selection.clearSelection()
    obj = engineering.create()
    obj.Nx, obj.Ny, obj.Nz = (10, 5, 3) if solid else (20, 7, 1)
    obj.Iterations = 8
    domain = document.addObject("Part::Feature", "Domain")
    domain.Shape = Part.makeBox(obj.Nx, obj.Ny, obj.Nz)
    obj.Domain = domain
    domain.Visibility = False
    document.recompute()
    return obj
