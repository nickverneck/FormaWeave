# SPDX-License-Identifier: MIT OR Apache-2.0
class GenerativeEngineeringPublic(Workbench):
    MenuText = "Generative Engineering"
    ToolTip = "Finite element and lattice studies"
    def Initialize(self):
        import engineering as ge
        names = ge.register()
        self.appendToolbar(self.MenuText, names)
        self.appendMenu(self.MenuText, names)
    def GetClassName(self):
        return "Gui::PythonWorkbench"
Gui.addWorkbench(GenerativeEngineeringPublic())
