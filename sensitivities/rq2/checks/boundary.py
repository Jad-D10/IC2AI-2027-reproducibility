"""Numerical QA only. Verify signs nearest one, without changing any decision."""
import csv,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import baseline, gains, screen
import numpy as np
from screen_selected import schur

def main(outdir):
    inherited = gains.centers()
    rows=[]
    for d in ('pilot','extension'):
        with (ROOT/d/'starts.csv').open() as f:
            hashes={'.'.join(r[k] for k in ('arm','split','law','policy','seed')):r['design_hash']
                    for r in csv.DictReader(f)}
        for path in sorted((ROOT/d/'training').glob('*.npz')):
            with np.load(path) as data:
                for field in data.files:
                    if not field.startswith('screened.') or not field.endswith('.radii'):
                        continue
                    key=field.rsplit('.',1)[0]
                    arm,i,law,policy,seed=key.split('.')
                    radii=data[field]
                    charged=data[key+'.scores']
                    retained=data[key+'.admitted']
                    X=baseline.proposal_matrix(np.zeros(baseline.DIMS[law]),charged,int(seed),.16)
                    assert baseline.array_hash(X)==hashes[key]
                    # For both endpoints, take the single closest radius per start.
                    # Also verify all decisions found to fail only the zero-delay check.
                    near=[int(np.nanargmin(abs(radii[:,m]-1))) for m in range(2)]
                    unique0=np.flatnonzero((radii[:,0]>=1)&(radii[:,1]<1)).tolist()
                    for j in sorted(set(near+unique0)):
                        g,_=gains.checked_gain(dict(law=law,x=X[j]), inherited)
                        rho=screen.radii(law,g)
                        assert np.array_equal(radii[j],rho)
                        exact=schur.classify(law,g)
                        assert np.array_equal(radii[j]<1,exact) and retained[j]==all(exact)
                        rows.append(dict(tag=key,evaluation=j+1,rho0=rho[0],rho8=rho[1],
                                         nearest0=int(j==near[0]),nearest8=int(j==near[1]),
                                         outside_only0=int(j in unique0),
                                         exact0=int(exact[0]),exact8=int(exact[1]),admitted=int(retained[j])))
    with (outdir/'boundary.csv').open('x') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
    assert sum(row['nearest0'] for row in rows)==sum(row['nearest8'] for row in rows)==720
    print('All decisions agree:',len(rows),'distinct proposal roles,',2*len(rows),'endpoint signs')
    for ms in ('0','8'):
        print(ms,'ms minimum distance to one',min(abs(r['rho'+ms]-1.) for r in rows))
    print('Outside only at 0 ms:',[r for r in rows if r['outside_only0']])

if __name__=='__main__':
    main(Path(sys.argv[1]))
