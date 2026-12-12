# Workbench installation

Use a compatible CPython 3.11 or later build of FreeCAD with PySide, Part and Mesh. A platform bundle includes the Python files and a matching native extension. The Linux x86-64 test used FreeCAD 26.3.0. Windows and macOS integration need verification. This is an independent workbench and has no official Addon Manager listing.

1. In the FreeCAD Python console run `print(App.getUserAppDataDir())`.
2. Close FreeCAD and extract the matching Workbench ZIP into Mod beneath that directory. Check for Mod/GenerativeEngineering/InitGui.py without an extra wrapper folder.
3. Restart and select Generative Engineering. Example planar and Example solid generate independent documents. Select Optimization, edit volume or element counts and run Optimize. Pause, resume or save JSON from the task panel. Close the task and select Optimization again before Surface. Save the document locally if needed.
4. For a supplied solid select it before New. To override the beam fixture, select the study and a face together for Support, then repeat for Load. Set both. Check the resolved grid, masks and spacing.

## Build from source

On Linux and macOS with Bash, use bash scripts/build-local.sh followed by python3 scripts/package.py. On Windows use cargo build --release --locked -p freecad-bridge -p ge-cli then py scripts/package.py target/release. Match the host architecture and Python ABI. Windows expects freecad_bridge.pyd, Linux and macOS expect freecad_bridge.so. macOS may require local approval or a signed build. Do not disable platform security checks.

Test the archive with python scripts/binding_test.py. On Linux set FREECAD_LIB to the directory containing FreeCAD.so and run bash scripts/smoke.sh dist/Workbench-*.zip with Xvfb and unzip installed. The test uses a temporary profile and checks both generated meshes. Installation archives are local artifacts and are not tracked in Git.
