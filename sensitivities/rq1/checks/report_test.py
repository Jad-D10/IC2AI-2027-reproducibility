"""Exercise CSV and Markdown writers using artificial data only."""
import os,sys,subprocess,tempfile,csv
from pathlib import Path
from itertools import product
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
import analysis as a, selection as s, secondary
from analysis import np

def save(p,rows):
    with p.open('x') as f:
        writer=csv.DictWriter(f,rows[0])
        writer.writeheader()
        writer.writerows(rows)
def trial(folder):
    candidates={}
    for arm,i,law,seed in product('ET',s.SPLITS,s.LAWS,s.SEEDS):
        v=np.ones((16,6))
        v[:,4]=0
        v[:,1]=seed
        v[:,5]=100-seed
        if law=='SMC-K-' or (arm=='T' and i%4==1 and law=='ABS-M'):
            v[:,2]=1.4
        candidates[arm,i,law,seed]={'g':np.ones(s.DIMS[law])*seed,'validation':v}
    data=s.select(candidates)
    save(folder/'choices.csv',data['choices'])
    save(folder/'support.csv',data['support'])
    records={}
    choices={}
    for r in data['choices']:
        p,i,f,b=r['procedure'],r['split'],r['first'],r['base']
        roles=[]
        if r['supported']:
            for law,key in ((f,'first_seed'),(b,'base_seed')):
                k=p[0],i,law,r[key]
                roles.append(k)
                y=np.ones((2,96,len(a.FIELDS)))
                if f=='ABS-M' and law==f: y[:,:,0]*=.90-(p[0]=='T')*.02
                if law=='SMC-K+': y[0,i]=np.nan
                records[k]=y
        choices[f,b,r['rule'],p,i]=roles or None
    flags=['high_mass','large_inertia_error','weak','strong_load','strong_moment']
    save(folder/'cases.csv',[dict(panel=p,case=i,**{k:i%2==0 for k in flags}) for p in a.PANELS for i in range(96)])
    a.load=lambda path:(20,choices,records)
    full=a.weights
    a.original.weights=a.weights=lambda n,j:full(n,j)[:50]
    rows=a.calculate(*a.load(folder))
    a.original.save(folder/'tables',rows)
    secondary.main(folder)
    subprocess.run([sys.executable,'-B',str(root/'checks/tables.py'),str(folder)],cwd=folder,check=True)
    assert len(list((folder/'comparisons').glob('*.md')))==9
    assert '−10.00' in (folder/'OVERVIEW.md').read_text()
    print('Synthetic report pipeline passed including zero support and stopped cases')
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        trial(Path(tmp))
