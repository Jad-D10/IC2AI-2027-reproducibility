"""Render a compact evidence table from the locked analysis and raw receipts."""
from pathlib import Path
import argparse,csv,json

def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))
def show(x):
    return f'{float(x):.2f}'.replace('-','−')
def ci(r,k):
    return f"{show(r[k])} [{show(r[k+'_lo'])}, {show(r[k+'_hi'])}]"
def md(labels,values):
    print('| '+' | '.join(labels)+' |')
    print('|'+'|'.join(['---']+['---:']*(len(labels)-1))+'|')
    for r in values:
        print('| '+' | '.join(map(str,r))+' |')
    print()
def main(dirs,tables):
    def read(name,law='all'):
        return [x for x in rows(tables/(name+'.csv')) if x['law']==law]
    def get(name):
        return {(x['arm'],x['panel'],x['delay_ms'],x['contrast']):x for x in read(name)}
    labels={'baseline':'Original','screened':'Screened'}
    def order():
        for a in labels:
            for d in ('0','8'):
                for p in 'AB':
                    yield a,p,d
    print('# Paired evidence across '+('20 splits' if len(dirs)==2 else 'pilot splits 1–3'))
    print('\nExploratory reuse of C5-X panels A and B, each 96 cases. The same fits appear in both panels. Units are percent for paired changes and percentage points for interactions. Brackets show marginal crossed 95% intervals from 5,000 whole-split and whole-case draws.\n')
    print('## Stability and cost\n')
    print('Each role uses three starts and 483 charged proposals. Rejected proposals count in the budget and skip simulation. Outside counts below refer to selected roles with radius ≥ 1. CPU includes proposal scoring and main validation inside each start.\n')
    md(['Search','Training','Fits','Infeasible','Outside 0 ms','Outside 8 ms','Proposals','Rejected','Invalid','Train calls','Train stops','Validation calls','Validation stops','CPU s'],
       ([labels[r['arm']],r['policy'],*[r[k] for k in ('fits','infeasible','unstable0','unstable8','proposals','rejected','invalid','train_calls','train_stops','validation_calls','validation_stops')],round(float(r['train_cpu_s'])+float(r['validation_cpu_s']),1)] for r in read('budget') if r['policy']!='all'))
    costs=[]
    for directory in dirs:
        for phase in ('fit','test'):
            j=json.loads((directory/(phase+'.json')).read_text())
            total=j['worker_cpu_s']+sum(v['cpu_s'] for v in j.get('face_checks',[]))
            costs.append([directory.name,phase,round(j['wall_s'],1),round(total,1),j.get('attempts','—'),j.get('stops','—')])
    md(['Block','Phase','Wall s','Worker CPU s','Test calls','Test stops'],costs)
    print('Wall includes setup and verification for each run. Worker CPU includes solver cross-checks, excluding the coordinator, compilation, separate exact audit and downstream bootstrap. See run logs for timing.\n')
    print('## Training interaction\n')
    print('B = 100 × (1 − Je_new / Je_base). Positive means lower tracking error. The two R/P medians in each split use common four-cell completions. I_R subtracts the P-trained median from the R-trained median. Each split has equal weight. Worst-rank limits vary missing pairs within each policy independently and quantify sensitivity to stops.\n')
    val=get('interactions')
    z=[]
    for a,p,d in order():
        r=val[a,p,d,'I_R']
        z.append([labels[a],d,p,r['complete']+'/'+r['planned'],ci(r,'P_B'),ci(r,'R_B'),ci(r,'I'),show(r['rank_lower'])+' to '+show(r['rank_upper']),ci(val[a,p,d,'I_L'],'I')])
    md(['Search','ms','Panel','Joint','P fit R/P','R fit R/P','I_R','I_R rank bounds','I_L'],z)
    delta=get('differences')
    md(['ms','Panel','Common eight','Screened − original I_R','Common six','Screened I_R − I_L'],
       ([d,p,r['complete'],ci(r,'delta'),q['complete'],ci(q,'delta')] for a,p,d in order() if a=='screened'
         for r in [delta[a,p,d,'I_R:screened-baseline']] for q in [delta[a,p,d,'I_R-I_L']]))
    print('## Direct contrasts\n')
    print('Each line uses its own completed pairs. P or R before the slash comparison identifies the tuning policy. “Fit” compares R tuning to P tuning with the indicated test allocator fixed. Positive V or X means more activity. Stops give new-only, base-only and both. The V/X count requires both paired changes inside ±5% and never filters the tracking estimate.\n')
    pair=get('contrasts')
    z=[]
    for a,p,d in order():
        if a!='screened':
            continue
        for label in ('P:R/P','R:R/P','P:L/P','R:L/P','P:R/L','R:R/L','fit:P','fit:L','fit:R'):
            r=pair[a,p,d,label]
            z.append([d,p,label.replace(':',' ').replace('fit','Fit'),r['joint']+'/'+r['planned'],ci(r,'B'),ci(r,'V'),ci(r,'X'),r['VX_5'],' / '.join(r[k] for k in ('new_only','base_only','both_stopped'))])
    md(['ms','Panel','Screened contrast','Joint','B','V','X','V/X within ±5%','Stops'],z)
    print('## Stops by arm\n')
    print('Each entry is the number of first stops among the indicated attempts. Columns name the test allocator. The complete tables also give axis changes, per-law exceptions and split estimates.\n')
    levels=read('levels')
    z=[]
    for a,p,d in order():
        for tr in 'PR':
            block={r['test']:r for r in levels if (r['arm'],r['panel'],r['delay_ms'],r['train'])==(a,p,d,tr)}
            z.append([labels[a],d,p,tr,*[block[x]['stops']+' / '+block[x]['attempts'] for x in 'PLR']])
    md(['Search','ms','Panel','Training','P','L','R'],z)
    print('The nominal screen covers only the interior fixed-reference derivative at the two sampled delays, with transverse ABS dynamics. It does not certify uncertain vehicles, maneuvers, a continuum of delays or hardware. Stop-free validation and nominal stability are distinct. Inconclusive differences do not establish equivalence.')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('dirs',nargs='+',type=Path)
    ap.add_argument('--tables',type=Path,required=True)
    args=ap.parse_args()
    main(args.dirs,args.tables)
