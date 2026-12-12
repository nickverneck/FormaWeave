# SPDX-License-Identifier: MIT OR Apache-2.0
"""Build local, non-publishing archives using a fixed member list."""
from pathlib import Path
import sys,zipfile,platform
root=Path(sys.argv[1] if len(sys.argv)>1 else "target/release-local/release")
base=Path("GenerativeEngineering")
dest=Path("dist")
dest.mkdir(exist_ok=True)
tag=platform.system().lower()+"-"+platform.machine()
lib={"win32":"freecad_bridge.dll","darwin":"libfreecad_bridge.dylib"}.get(sys.platform,"libfreecad_bridge.so")
ext="freecad_bridge.pyd" if sys.platform=="win32" else "freecad_bridge.so"
common={Path(p).name:Path(p) for p in ["THIRD_PARTY.md","LICENSE-APACHE","LICENSE-MIT","docs/NOTICES.txt","docs/dependencies.csv"]}
def pack(name,files,prefix=""):
    path=dest/f"{name}-{tag}.zip"
    with zipfile.ZipFile(path,"w") as z:
        for key,p in sorted({**common,**files}.items()):
            assert p.is_file() and not p.is_symlink()
            attr=zipfile.ZipInfo(prefix+key)
            attr.external_attr=(0o100755 if key=="ge-cli" else 0o100644)<<16
            z.writestr(attr,p.read_bytes(),compress_type=zipfile.ZIP_DEFLATED)
    with zipfile.ZipFile(path) as z:assert z.testzip() is None
    print(path)
workbench={p:base/p for p in ["InitGui.py","engineering.py","demo.py","package.xml"]}
pack("Workbench",{**workbench,ext:root/lib},base.name+"/")
pack("Bindings",{ext:root/lib})
exe="ge-cli.exe" if sys.platform=="win32" else "ge-cli"
pack("CLI",{exe:root/exe})
