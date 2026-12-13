"""Run all finite checks using the Python standard library and C++17."""
import os, pathlib, subprocess, sys, tempfile
here=pathlib.Path(__file__).resolve().parent
os.chdir(here)
if not __debug__: raise RuntimeError('Enable Python assertions')
def run(*args):
 print('Checking',*(pathlib.Path(s).name for s in args),flush=True)
 subprocess.run(args,check=True)
flags=['--sanitize'] if '--sanitize' in sys.argv else []
for name in ['octa.py','reflection.py','compression.py']:run(sys.executable,'-B',name)
with tempfile.TemporaryDirectory() as d:
 for stem in ['pair','fan']:
  out=str(pathlib.Path(d)/(stem+'-check'))
  opts=['-fsanitize=undefined','-fno-sanitize-recover=all'] if flags else []
  run(os.environ.get('CXX','c++'),'-O3','-std=c++17',*opts,stem+'.cpp','-o',out)
  run(out)
print("PASS all requested checks")
