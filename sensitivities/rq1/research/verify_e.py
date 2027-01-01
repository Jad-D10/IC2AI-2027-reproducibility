"""Reconcile archived E records, physical development replay and validation choices."""
import experiment as e
from experiment import np,csv,json,gzip,DATA
import archive,selection
from collections import defaultdict

def validation(path):
    v=defaultdict(list)
    with gzip.open(path,'rt') as f:
        for r in csv.DictReader(f):
            key=int(r['split']),r['law'],int(r['seed'])
            j=len(v[key])
            assert (int(r['id']),int(r['delay']))==(e.PLAN[key[0]-1]['validation'][j//2],(j%2)*4)
            num=lambda k:float(r[k]) if r[k] else np.nan
            v[key].append([num('loss'),num('Je'),num('V'),num('X'),int(bool(r['stop'])),num('Jt'),
                           *[num(k) for k in ('z','roll','pitch','yaw')]])
    assert len(v)==420 and all(len(rows)==16 for rows in v.values())
    return {k:np.array(a) for k,a in v.items()}

def original():
    refs=archive.load()
    val=validation(DATA/'validation_E.csv.gz')
    for k,r in refs.items():
        assert np.array_equal(val[k],np.column_stack((r['validation'],r['jt'],r['axes'])),equal_nan=True), k
        r['validation']=val[k][:,:6]
    return {('E',*k):r for k,r in refs.items()}

def compare(tables):
    orig=json.loads((e.C8/'comparison/pretest/short.json').read_text())
    lookup={(r['split'],r['family']+'-'+r['first'],r['family']+'-'+r['base']):r for r in orig['pairs']}
    checks=0
    for r in tables['choices']:
        if r['procedure']!='EE':
            continue
        i,rule=r['split'],r['rule']
        a,b=(e.KMAP.get(r[k],r[k]) for k in ('first','base'))
        ref=lookup[i,a,b]
        for field in ('pool','eligible','complete','unique_pool','unique_eligible','closest_factor'):
            assert r[field]==ref[field],(i,a,b,field)
        if rule=='joint':
            assert r['hits']==ref['hits']
        chosen=[e.key(i,r[k],r[k+'_seed']) for k in ('first','base')] if r['supported'] else None
        assert chosen==ref[rule],(r,ref)
        checks+=1
    assert checks==360
    ids=next(r['split_ids'] for r in tables['support'] if r['procedure']=='EE' and
             r['rule']=='joint' and r['first']=='ABS-M' and r['base']=='ABS-S')
    assert len(ids.split())==14
    return ids

if __name__=='__main__':
    baseline=original()
    tables=selection.select(baseline)
    ids=compare(tables)
    print('PASS E, all 420 starts and 6,720 validation records including Jt and axes match.')
    print('PASS 360 free/joint choices from C8. Matched ABS M/S',ids)
    print('Matched and unrestricted selected E roles:',len({(r['split'],r[k],r[k+'_seed']) for r in tables['choices'] if r['supported'] for k in ('first','base')}))
