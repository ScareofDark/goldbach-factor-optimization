"""Standard-library regression tests. Large C++ scans are separate."""
from pathlib import Path
import argparse
import json
import os
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PHASE = HERE / 'phase-2026-12-17'
MOMENTS = HERE / 'moments-2026-12-19'
PAPER = HERE.parent / 'papers' / '05-level-of-distribution'
if not __debug__:
    raise RuntimeError('Assertions must be enabled')


def execute(*args, cwd=HERE, environment=None):
    child = subprocess.run(args, cwd=cwd, capture_output=True, encoding='utf8',
                           env=environment or {**os.environ, 'PYTHONUTF8':'1'})
    if child.returncode or child.stderr:
        raise RuntimeError(child.stdout + child.stderr)
    return child.stdout


def finite():
    tasks = [(PHASE, name, record) for name,record in [
        ('checks','checks'), ('rank_checks','rank_tests'), ('test_lift','lift'),
        ('sharp','sharp'), ('rows','rows'), ('slope_checks','slopes'),
        ('projection_checks','projection'), ('nodes','nodes')]]
    tasks += [(HERE / f'{base}-2026-12-17','checks','checks')
              for base in ('alternating','paired')]
    tasks.append((MOMENTS, 'constants', 'constants'))
    tasks.append((MOMENTS, 'cells', 'cells'))
    tasks.append((MOMENTS, 'witness', 'witness'))
    for folder, source, record in tasks:
        output = execute(sys.executable, '-B', source+'.py', cwd=folder)
        assert json.loads(output) == json.loads((folder/(record+'.json')).read_text(encoding='utf8')), source
        print('matched', folder.name, record, flush=True)
    out = execute(sys.executable, '-B', 'worst.py', cwd=HERE / 'shared-2026-12-16')
    assert '843632 965 1 46' in out and 'PASS' in out
    print(out.strip())
    lines = (MOMENTS / 'scan.txt').read_text(encoding='utf8').splitlines()
    assert len(lines)==17 and lines[0].startswith('limit 134217728 scale 8192 ')
    last_d, last_a = 0,1
    for exp,line in enumerate(lines[1:],12):
        parsed = re.fullmatch(r'through (\d+) tested (\d+) nonpositive 0 worst (\d+) Dupper (\d+) Alower (\d+) ties 1',line)
        assert parsed, line
        size,n,w,d,a = map(int, parsed.groups())
        assert size==2**exp and n==size//2-2 and 6<=w<=size and w%2==0
        assert d*last_a >= a*last_d and 1000*d<776*a
        last_d,last_a = d,a
    assert (w,d,a)==(131085824,9032454508659720,11650080673779820)
    print('PASS finite tests and recorded scan summary. Full C++ replay is separate.')


def lean(executable, cache):
    env = {**os.environ, 'PYTHONUTF8':'1'}
    if cache:
        lake = Path(cache).resolve()/'.lake'
        paths = [lake/'build/lib/lean', *sorted(lake.glob('packages/*/.lake/build/lib/lean'))]
        assert paths[0].is_dir() and len(paths)>1
        env['LEAN_PATH'] = os.pathsep.join(map(str,paths))
    version = execute(executable,'--version',environment=env)
    print(version.strip(),flush=True)
    assert '4.33.1' in version
    total = 0
    for path in [PAPER/'Shifted.lean', *sorted(HERE.glob('*/*.lean'))]:
        content = path.read_text(encoding='utf8')
        assert not re.search(r'\b(sorry|admit|unsafe|axiom|sorryAx|native_decide)\b',content)
        declarations = re.findall(r'^theorem (\w+)',content,flags=re.M)
        output = execute(executable, str(path), environment=env)
        names = []
        for line in output.splitlines():
            hit = re.fullmatch(r"'[\w.]+\.(\w+)' depends on axioms: \[([^]]*)\]",line)
            assert hit and set(hit[2].split(', ')) <= {'propext','Classical.choice','Quot.sound'},line
            names.append(hit[1])
        assert declarations==names and names, (path.name,names)
        total += len(names)
        print('Lean',path.name,len(names),flush=True)
    print('PASS',total,'theorem declarations, standard axioms only')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lean', action='store_true', help='Check the Lean files instead of the Python tests')
    parser.add_argument('--lean-bin', default='lean', help='Lean 4.33.1 executable')
    parser.add_argument('--mathlib', help='Mathlib checkout with built .lake cache, if LEAN_PATH is unset')
    args = parser.parse_args()
    if args.lean:
        lean(args.lean_bin,args.mathlib)
    else:
        finite()
