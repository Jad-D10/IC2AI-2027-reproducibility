"""Render all contrasts, preserving both panel labels, coverage, uncertainty and gaps."""
from pathlib import Path
import csv, sys
from collections import defaultdict

path=Path(sys.argv[1])
out=Path('comparisons')
out.mkdir(exist_ok=True)
def read(name):
    with (path/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))
def index(rows,*fields):
    tab={tuple(r[x] for x in fields):r for r in rows}
    assert len(tab)==len(rows)
    return tab

keys=['first','base','rule']
S=index(read('support'),*keys,'procedure')
C=index(read('choices'),*keys,'procedure','split')
A=index(read('tables/paired'),*keys,'scope','panel','procedure','metric')
B=index(read('tables/changes'),*keys,'scope','panel','change','metric')
H=index(read('tables/coverage'),*keys,'scope','procedure')
pairs=list(dict.fromkeys(k[:2] for k in S))
proc=('EE','ET','TE','TT')
changes=('TT-EE','TE-EE','TT-ET','ET-EE','TT-TE','TT-TE-ET+EE')
panels=('T1','T2')
scores=('Jt','Je','V','X')
axes=('z','roll','pitch','yaw')
metrics=(*scores,*axes)
stages=[('free','own','Unrestricted'), ('joint','own','Activity matched on each procedure’s eligible splits'),
        ('joint','common','Activity matched on common splits and common completions')]

def f(x):
    return ('%.2f'%float(x)).replace('-','−').replace('−0.00','0.00')
def ci(r):
    if not r['point']: return '—'
    return f(r['point'])+' ['+f(r['lo'])+', '+f(r['hi'])+']'
def table(cols,rows):
    def row(values): return '| '+' | '.join(map(str,values))+' |'
    assert all(len(values)==len(cols) for values in rows)
    return '\n'.join([row(cols),row(['---']*len(cols)),*map(row,rows)])
def name(pair):
    return ' / '.join(pair).replace('SMC-K-', 'SMC-K−')
def target(pair):
    return ('_'.join(pair).replace('K-', 'Kminus').replace('K+', 'Kplus')+'.md')
def count(r):
    return str(r['scored'])+'/'+str(r['attempts'])
def stops(r):
    return ' / '.join(r[x] for x in ('first_stop','base_stop','both_stop'))
def undefined(lines):
    vals={int(r['undefined']) for r in lines if r['point']}
    if not vals: return '—'
    if len(vals)==1: return str(min(vals))
    return str(min(vals))+'–'+str(max(vals))
def swapped(pair,rule,p,q):
    z=[]
    for i in range(1,21):
        a,b=[C[*pair,rule,v,str(i)] for v in (p,q)]
        assert a['supported']==b['supported']
        if a['supported']=='1':
            z.append(any(a[s+'_hash']!=b[s+'_hash'] for s in ('first','base')))
    return f'{sum(z)}/{len(z)}' if z else '—'

preface=('E denotes Je and T denotes tolerance-scaled Jt. The first letter sets the training criterion and the second sets validation ranking. '
         'Activity matching requires agreement on V and X in at least eight common validation conditions, with all 16 completed. Every eligible test attempt counts, even outside that band. '
         'Changes are 100 × (geometric first/base ratio − 1) in percent with paired 95% crossed bootstrap intervals. Negative means lower for the first law. '
         'A dash indicates unavailable support. T1 and T2 are reused panels with the same fitted controllers. These comparisons are exploratory.')
for pair in pairs:
    doc=[f'# {name(pair)}', '[Overview](../OVERVIEW.md) · [Design](../DESIGN.md) · [Split details](../evidence/tables/by_split.csv) · [Raw contrasts and paired means](../evidence/tables/paired.csv)',
         preface, '## Development support',
         'Every unrestricted procedure uses splits 1–20. Below are all eligible matched splits. The common row intersects the four lists. The last two columns count split pairs in which switching from Je to Jt ranking changed at least one gain vector, keeping the training pool fixed.']
    rows=[]
    for p in proc:
        r=S[*pair,'joint',p]
        rows.append([p,r['splits'],r['split_ids'] or '—',*[swapped(pair,rule,p,p[0]+'T') if p[1]=='E' else '' for rule in ('free','joint')]])
    rows.append(['Common',r['common_splits'],r['common_ids'] or '—','',''])
    doc.append(table(['Procedure','Splits','Eligible IDs','Swaps unrestricted','Swaps matched'],rows))
    doc.append('Test activity hits require both ratios inside the same factor of 1.05. Stops list first only, base only and both. The scored column uses joint completions, intersected across all four procedures in the common table. Hits and stops use the current procedure’s attempts on those splits. Half counts splits with ≥48 hits. Undefined counts refer to 5,000 bootstrap draws for the eight ratio metrics. The last column shows only the historical Campaign 8 practical screen across both panels.')
    for rule,scope,label in stages:
        doc.append('## '+label)
        summary=[];activity=[];axis=[]
        for p in proc:
            h=H[*pair,rule,scope,p]
            for panel in panels:
                values=[A[*pair,rule,scope,panel,p,x] for x in metrics]
                r=values[0]
                summary.append([p,panel,r['splits'],*[ci(x) for x in values[:4]]])
                axis.append([p,panel,*[ci(x) for x in values[4:]]])
                hist='—' if not h['historical_first'] else ('First' if h['historical_first']=='1' else 'Base' if h['historical_base']=='1' else 'Neither')
                activity.append([p,panel,count(r),stops(r),r['hits']+'/'+r['attempts'],h['half_'+panel],h['half_both'],undefined(values),hist])
        doc += [table(['Procedure','Panel','Splits',*scores],summary),table(['Procedure','Panel',*axes],axis),
                table(['Procedure','Panel','Scored','Stops','Hits','Half','Half both','Undefined','C8 screen'],activity)]
    doc.append('## Paired change in the first/base contrast')
    doc.append('All entries below are percentage points on identical splits and common completed attempts across all four procedures. '
               'TT−EE combines both changes. TE−EE and TT−ET change training alone. ET−EE and TT−TE change validation ranking alone. '
               'The last contrast is the difference between those ranking effects. '
               'Negative means the first/base contrast shifted downward. See [all paired changes](../evidence/tables/changes.csv) for the corresponding two-procedure overlaps.')
    for rule,label in (('free','Unrestricted'),('joint','Activity matched')):
        doc.append('### '+label)
        for subset in (scores,axes):
            rows=[]
            for change in changes:
                for panel in panels:
                    values=[B[*pair,rule,'common',panel,change,m] for m in subset]
                    r=values[0]
                    rows.append([change.replace('-','−'),panel,r['splits'],count(r),*[ci(x) for x in values],undefined(values)])
            doc.append(table(['Change','Panel','Splits','Scored',*subset,'Undefined'],rows))
    (out/target(pair)).write_text('\n\n'.join(doc)+'\n')
doc=['# All nonlinear comparisons',preface,'Each comparison links to its full EE, ET, TE and TT tables, including every eligible split, all four axes, activity, guards, common-support analysis and changes. '
     'The EE and TT columns show each procedure on its own support. The final column uses common splits and completions to estimate the paired change in Jt in percentage points. '
     'The three split counts are EE, TT and common. TT stops are first only, base only and both. Hits count joint V and X agreement across all TT attempts.']
for rule,label in (('free','Unrestricted'),('joint','Activity matched')):
    doc.append('## '+label)
    rows=[];scores2=[]
    for pair in pairs:
        for panel in panels:
            e,t=[A[*pair,rule,'own',panel,p,'Jt'] for p in ('EE','TT')]
            d=B[*pair,rule,'common',panel,'TT-EE','Jt']
            link=f'[{name(pair)}](comparisons/{target(pair)})'
            rows.append([link,panel,' / '.join(z['splits'] for z in (e,t,d)),ci(e),ci(t),ci(d)])
            scores2.append([link,panel,*[ci(A[*pair,rule,'own',panel,'TT',x]) for x in scores[1:]],stops(t),t['hits']+'/'+t['attempts']])
    doc += [table(['Pair','Panel','Splits','EE Jt (%)','TT Jt (%)','Paired change (pp)'],rows),table(['Pair','Panel','TT Je (%)','TT V (%)','TT X (%)','TT stops','TT hits'],scores2)]
Path('OVERVIEW.md').write_text('\n\n'.join(doc)+'\n')
print('Rendered overview and',len(pairs),'full pair reports')
