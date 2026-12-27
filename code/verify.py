"""Run all exact checks from source. No input transcripts required."""
from pathlib import Path
import sys, subprocess
root=Path(__file__).resolve().parent
if not __debug__: raise RuntimeError("enable assertions")
for key in ('bounds','unique','cycle','saddle','audit_saddle','transient','threshold','moments','level','spanned',
            'partial','sink','audit_sink','stationary_transition','audit_transitions','algebraic','det','comp','innovation','limitsink','box','smallbeta','benchmark_match','longcheck','ties','glob_audit','critical21','reversal_run'):
    v=subprocess.run([sys.executable,'-B',str(root/'certificates'/(key+'.py'))],
                     check=True,capture_output=True,text=True)
    print(key)
    print(v.stdout)
    if '--record' in sys.argv:
        (root/'logs').mkdir(exist_ok=True)
        (root/'logs'/(key+'.txt')).write_text(v.stdout,encoding='utf-8')
subprocess.run([sys.executable,"-B",str(root/"four_state"/"second.py")],check=True)
print("PASS all twenty-eight core checks and four-state comparison")
