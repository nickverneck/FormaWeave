# SPDX-License-Identifier: MIT OR Apache-2.0
"""Fail closed on unexpected tracked names, nonregular entries or binary blobs."""
import subprocess
from pathlib import Path
import re
def git(*args):
    return subprocess.check_output(['git',*args])

scope = Path('PUBLIC_FILES.txt').read_text().splitlines()
if scope != sorted(set(scope)):
    raise SystemExit('Manifest must be sorted and unique')
listed = git('ls-files','--stage','-z').decode().strip('\0').split('\0')
if sorted(line.split('\t',1)[1] for line in listed)!=scope:
    raise SystemExit('Tracked files differ from PUBLIC_FILES.txt')
for line in listed:
    metadata,path=line.split('\t',1)
    mode,oid,stage=metadata.split()
    if mode not in ['100644','100755'] or stage!='0':
        raise SystemExit('Requires ordinary files: '+path)
    raw=git('cat-file','blob',oid)
    text=raw.decode('utf8')
    if b'\0' in raw or re.search(r'(?i)\.(stl|step|stp|fcstd|3mf|zip|dll|so|pyd|png|jpg)$',path):
        raise SystemExit('Forbidden file: '+path)
    if path.endswith('.svg'):
        from xml.etree import ElementTree
        if any(node.tag.split('}')[-1] not in ('svg','rect') or
               set(node.attrib)-{'width','height','x','y','opacity','viewBox','fill'}
               for node in ElementTree.fromstring(text).iter()):
            raise SystemExit('Unexpected SVG content')
print('Reviewed manifest entries:',len(scope))
