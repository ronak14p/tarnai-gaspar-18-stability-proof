"""Each mutation is submitted to the command-line checker with assertions disabled."""
import json, subprocess, tempfile, sys
from pathlib import Path
root=Path(__file__).resolve().parent
cases=[
    ('paired displacement',lambda d: [d['center'][i].__setitem__(2,d['center'][i][2]+10**26)
                                       for i in (0,1)],'nonlinear residual'),
    ('cosine shifted',lambda d:d.update(cosine=d['cosine']+10**15),'cosine'),
    ('edge removed',lambda d:d['edges'].pop(),'edges'),
    ('slope understated',lambda d:d.update(slope=['1092.52','1092.527371390']),'slope'),
    ('curvature overstated',lambda d:d.update(quadratic=['27540348.82','27540349']),'quadratic'),
    ('endpoint too small',lambda d:d.update(endpoint=['0','.00010952']),'endpoint enclosure')]
with tempfile.TemporaryDirectory(dir=root) as t:
    test=Path(t)/'mutation.json'
    for name,mutate,why in cases:
        d=json.loads((root/'certificate.json').read_text())
        mutate(d)
        test.write_text(json.dumps(d))
        r=subprocess.run([sys.executable,'-I','-B','-O',str(root/'verify_certificate.py'),str(test)],
                         text=True,capture_output=True)
        if r.returncode!=1 or r.stderr.strip()!='REJECT '+why:
            sys.exit('UNEXPECTED '+name+' '+str(r))
        print('PASS',name,'->',r.stderr.strip())
