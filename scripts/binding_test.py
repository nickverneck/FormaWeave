# SPDX-License-Identifier: MIT OR Apache-2.0
"""Load the packaged extension and solve an independent tiny elasticity example."""
import json
import sys
import tempfile
import zipfile
from pathlib import Path
with tempfile.TemporaryDirectory() as tmp:
    with zipfile.ZipFile(next(Path("dist").glob("Bindings-*.zip"))) as z:
        z.extractall(tmp)
    sys.path.insert(0,tmp)
    import freecad_bridge
    events=[]
    density=freecad_bridge.run(json.dumps(dict(grid=[9,4,1],iterations=4)),
                               lambda s: events.append(json.loads(s)) is None)
    assert len(density)==36 and len(events)>1
    assert all(0<=d<=1 for d in density)
    assert events[-1]['compliance']>0
    print('binding check passed')
