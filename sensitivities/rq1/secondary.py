"""C8 descriptive outputs only. Preserve triplet support and paired selections."""
import analysis as a
from analysis import np,csv,Path,original,N,FIELDS
from itertools import product
import sys
from collections import defaultdict

def calculate(path,n,choices,records):
    with (path/'cases.csv').open() as f:
        cases=list(csv.DictReader(f))
    assert [(r['panel'],int(r['case'])) for r in cases]==list(product(a.PANELS,range(N)))
    rows=defaultdict(list)
    for j,panel in enumerate(a.PANELS):
        flags={k:np.array([r[k]=='True' for r in cases if r['panel']==panel])
               for k in ('high_mass','large_inertia_error','weak','strong_load','strong_moment')}
        for p in a.PROCEDURES:
            free={}
            for (x,y),rule in product(a.PAIRS,a.RULES):
                pair=a.selected(n,choices,records,x,y,rule,p,j)
                if rule=='free':
                    assert pair.eligible.all()
                    for law,u in [(x,pair.a),(y,pair.b)]:
                        assert np.array_equal(free.setdefault(law,u),u,equal_nan=True)
                for label,flag in flags.items():
                    for value in (True,False):
                        left,right=[u[pair.eligible][:,flag==value] for u in (pair.a,pair.b)]
                        both,_,c=original.count_pairs(left,right)
                        ok=both.any(1)
                        r=np.log(left[...,a.J]/right[...,a.J])
                        means=original.divide(np.nansum(r,1),both.sum(1))[ok]
                        rows['robustness'].append(dict(first=x,base=y,panel=panel,procedure=p,rule=rule,
                            stratum=label,present=value,cases=int((flag==value).sum()),splits=int(pair.eligible.sum()),
                            fits=int(ok.sum()),**c,Jt_pct=original.pct(means.mean()) if len(means) else None))
            for law in ('ABS-K','SMC-K-','SMC-K+'):
                family=law[:3]
                for metric in ('Je','Jt'):
                    args=[free[k][...,FIELDS.index(metric)] for k in (family+'-S',law,family+'-M')]
                    triple=np.isfinite(sum(args))
                    sw=original.weights(n,0)
                    cw=original.weights(N,j+1)
                    total,_=original.crossed(np.where(triple,np.log(args[0]/args[2]),np.nan),sw,cw)
                    nonpositive=int((total[1:]<=0).sum())
                    for r in original.common_gap(*args,panel):
                        if r['term']=='captured' and np.isfinite(r['point']):
                            assert r['undefined']==nonpositive
                        rows['gap'].append(dict(panel=panel,procedure=p,retuned=law,metric=metric,
                            nonpositive_draws=nonpositive,**r))
    return rows

def main(path):
    rows=calculate(path,*a.load(path))
    original.save(path/'ancillary',rows)
    print({k:len(v) for k,v in rows.items()})
if __name__=='__main__':
    main(Path(sys.argv[1]))
