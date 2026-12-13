# SPDX-License-Identifier: MIT OR Apache-2.0
"""Linux NVIDIA telemetry. Build refine in release mode first."""
import resource
import subprocess
import time

def used():
    return int(subprocess.check_output(['nvidia-smi','--id=0','--query-gpu=memory.used','--format=csv,noheader,nounits']))

if __name__=='__main__':
    base=peak=used()
    with subprocess.Popen(['target/release/refine','largest']) as proc:
        while proc.poll() is None:
            peak=max(peak,used())
            time.sleep(.5)
    print('Adapter 0 MiB baseline / sampled peak',base,peak,'child max RSS KiB',resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    raise SystemExit(proc.returncode)
