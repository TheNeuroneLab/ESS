"""Rebuild the numerical package on Windows. The optional argument is an extra Python package directory."""
import os
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
compiler = Path(os.environ['WINDIR']) / 'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
exe = root / 'Study.exe'
env = os.environ.copy()


def run(*args):
    subprocess.run([str(a) for a in args], cwd=root, env=env, check=True)

def script(name):
    bootstrap = ("import runpy,sys; from pathlib import Path; "
                 "sys.path[:0]=[str(Path.cwd())]+sys.argv[2:]; "
                 "runpy.run_path(sys.argv[1],run_name='__main__')")
    run(sys.executable, '-c', bootstrap, name, *sys.argv[1:])

run(compiler, '/nologo', '/optimize+', '/platform:x64', '/out:Study.exe',
    'IntervalSpline.cs', 'TiledIndex.cs', 'PrefixMoments.cs', 'Study.cs', 'Scaling.cs', 'SlopeStudy.cs')
script('prepare.py')
run(compiler, '/nologo', '/optimize+', '/platform:x64', '/out:HybridAudit.exe',
    'HybridAudit.cs', 'IntervalSpline.cs', 'TiledIndex.cs', 'PrefixMoments.cs')
for folder in ('results', 'figures', 'tables'):
    (root / folder).mkdir(exist_ok=True)
run(root / 'HybridAudit.exe')
script('small_scores.py')
run(compiler, '/nologo', '/optimize+', '/platform:x64', '/out:CalendarCost.exe',
    'CalendarCost.cs', 'IntervalSpline.cs', 'TiledIndex.cs')
run(root / 'CalendarCost.exe')
script('calendar_summary.py')
for mode in ('census', 'tiled', 'extended'):
    run(exe, mode)
run(exe, 'bench', 'inputs/Dongsi_PM2.5_test.tsv', '65536')
run(exe, 'scaling')
run(exe, 'precision')
script('verify.py')
script('analyze.py')
run(exe, 'slopes')
run(exe, 'sample')
script('diagnostics.py')

# Review experiments. NGRIP source file: see README.
run(compiler, '/nologo', '/optimize+', '/platform:x64', '/out:Revision.exe',
    'Revision.cs', 'IntervalSpline.cs', 'TiledIndex.cs', 'PrefixMoments.cs')
for folder in ('inputs', 'results', 'audit', 'poly'):
    (root / 'revision' / folder).mkdir(parents=True, exist_ok=True)
script('revision_prepare.py')
rev = root / 'Revision.exe'
run(rev, 'timing', 'inputs/Dongsi_PM2.5_test.tsv', 'revision/results/timing.csv')
run(rev, 'breakeven', 'revision/results/breakeven.csv')
run(rev, 'poly', 'revision/poly', 'revision/audit')
for name in ('ngrip', 'anomaly', 'raw'):
    run(rev, 'census', 'revision/%s.spec' % name, 'revision/results/%s.csv' % name)
lines = (root / 'revision/raw.spec').read_text().splitlines()
(root / 'revision/sampling.spec').write_text('\n'.join(x[:-4] for x in lines if '_train' in x) + '\n')
run(rev, 'sampling', 'revision/ngrip.spec', 'revision/results/sampling_ngrip.csv')
run(rev, 'sampling', 'revision/sampling.spec', 'revision/results/sampling_beijing.csv')
rows = ['method,n,data,states,index,peak_ws,peak_paged,sse']
for n in (16384, 262144, 1048576):
    for method in range(7):
        rows.append(subprocess.run([str(rev), 'memory', str(method), str(n)], cwd=root, env=env,
                                   check=True, capture_output=True, text=True).stdout.strip())
(root / 'revision/results/memory.csv').write_text('\n'.join(rows) + '\n')
# These scripts start worker processes and need an importable main module.
child = dict(env, PYTHONPATH=os.pathsep.join([*sys.argv[1:], env.get('PYTHONPATH', '')]))
for args in (['revision_checks.py', k] for k in ('reference', 'sensitivity', 'ngrip_refits', 'seasonal')):
    subprocess.run([sys.executable, *args], cwd=root, env=child, check=True)
for name in ('revision_offset.py', 'revision_theory.py', 'revision_tables.py'):
    subprocess.run([sys.executable, name], cwd=root, env=child, check=True)
