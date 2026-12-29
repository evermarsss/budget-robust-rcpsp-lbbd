"""Run from COR-revision. Recompute comparisons and vector figures."""
from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
from ast import literal_eval
import numpy as np
import pandas as pd
from scipy.stats import binomtest


def read(batch):
    a = pd.read_csv(f'data/{batch:02}.csv')
    a['project'] = a.instance.str.split('__').str[0]
    a['opt'] = a.status.astype(str).isin(['2','OPTIMAL','101'])
    a['time'] = a.full_algorithm_seconds
    a['pct'] = 100 * (a.gap if 'gap' in a else a.get("final_gap", np.nan))
    return a.set_index(['project','gamma','seed']).sort_index()

def method(data, name):
    a = data[data.method == name]
    assert a.index.is_unique
    return a

def compare(a,b):
    assert a.index.equals(b.index)
    both = a.opt & b.opt
    limit = ~a.opt & ~b.opt
    ratio = (b.time/a.time)[both]
    print('opt, both, faster, ratio, time, limits, gap',
          a.opt.sum(), b.opt.sum(), both.sum(), (ratio>1).sum(), round(ratio.median(),3),
          *[round(x.time[both].median(),3) for x in (a,b)],limit.sum(),
          *[round(x.pct[limit].mean(),3) for x in (a,b)])

def size(a):
    print('size',a[['initial_variables','initial_constraints','initial_nonzeros','build_seconds','root_lp','root_search_bound']].median().round(3).tolist(),a.root_search_bound.count())

main=read(1)
full=method(main,'cor_witness34')
bg=method(main,'bold_common_sgs')
# Section 5 v1.1. LP diagnostic times are outside the reported total.
assert full.index.equals(bg.index)
both_opt = full.opt & bg.opt
branched = both_opt & (full.nodes > 1) & (bg.nodes > 1)
for mask, fields in [(full.opt.notna(), ['root_lp_seconds']),
                     (both_opt, ['build_seconds', 'solver_seconds']),
                     (branched, ['solver_seconds', 'nodes'])]:
    for field in fields:
        x, y = bg.loc[mask,field], full.loc[mask,field]
        assert x.notna().all() and y.notna().all()
        print(field, len(x), 'BG, LBBD, LBBD smaller', x.median(), y.median(), (y<x).sum())
for batch in (14,15):
    runs = method(read(batch), 'full')
    t = runs[runs.status.astype(str) == '9']
    assert t.root_bound_source.eq('MIPNODE_root').all()
    assert t[['sgs_ub','objective','final_bound','root_search_bound','node_count']].notna().all().all()
    better_ub = t.sgs_ub - t.objective > 1e-5
    better_lb = t.final_bound - t.root_search_bound > 1e-5
    print(batch, len(t), 'UB, LB, neither, nodes', better_ub.sum(), better_lb.sum(),
          (~(better_ub | better_lb)).sum(), t.node_count.median())
for batch in [1,24]:
    d=read(batch)
    for gamma, part in list(d.groupby(level='gamma'))+[('all',d)]:
        print(batch,gamma)
        compare(method(part,'cor_witness34'),method(part,'bold_common_sgs'))
f=full.xs(15,level='gamma',drop_level=False)
b=bg.loc[f.index]
for x in [b,f]:
    size(x)
common=f.root_search_bound.notna() & b.root_search_bound.notna()
print('common roots',common.sum(),[x.root_search_bound[common].median() for x in (f,b)])
for batch in [3,5,6,9]:
    for name,x in read(batch).groupby('method'):
        print(name)
        compare(f,x)
        print(x.node_count.median(),x.callback_counts.map(literal_eval).map(lambda c:c.get('cuts_submitted',0)).sum())
print('full',f.nodes.median(),f.cuts_submitted.sum())
all30=read(8)
for gamma,x in all30.groupby(level='gamma'):
    print('J30',gamma,x.opt.sum(),x.time[x.opt].median(),x.pct[~x.opt].mean())
for batch in [14,15]:
    d=read(batch)
    if batch==15:
        repairs=read(26)
        for idx,r in repairs.iterrows():
            mask=(d.index==idx)&(d.method==r.repaired_method)
            assert mask.sum()==1
            for col in ['opt','time','pct','callback_counts','root_search_bound','build_seconds','root_lp']:
                d.loc[mask,col]=r[col]
    a=method(d,'full')
    size(a)
    print(literal_eval(a.row_families.iloc[0])['transitivity'],a.row_families.map(literal_eval).map(lambda c:c['transitivity']).median())
    timing_exclusions=d.index[d.build_seconds>1200]
    for name,x in d.groupby('method'):
        timed=x[~x.index.isin(timing_exclusions)]
        c=timed.callback_counts.map(literal_eval)
        calls=sum(v.get('sp1_calls',0) for v in c)
        seconds=sum(v.get('sp1_seconds',0) for v in c)
        print(name,x.opt.sum(),x.time[x.opt].median(),x.pct[~x.opt].mean(),calls,seconds,100*seconds/timed.time.sum())
        if name=='full':
            continue
        compare(a,x)
        delta=(a.pct-x.pct)
        for v in [delta[~a.opt & ~x.opt],delta.groupby(level='project').mean()]:
            w,l=(v < -1e-6).sum(),(v > 1e-6).sum()
            print(w,len(v)-w-l,l,binomtest(w,w+l).pvalue if w+l else 1)

import plot
print('LP difference', (f.root_lp-b.root_lp).round(5).value_counts())
for batch in (1,24):
    d=read(batch)
    assert d.mip_start_accepted.all()
    for field in ['sgs_ub','sgs_arc_sha256']:
        assert d.groupby(level=[0,1,2])[field].nunique().eq(1).all()
for batch in (2,13,16,17,20,22):
    d=pd.read_csv(f'data/{batch:02}.csv')
    print(batch,d.groupby(['gamma','method','status']).size().to_dict())
m=read(4)
layered=method(m,'layered_m_lp')
global_m=method(m,'global_m_lp')
print('M ratio', (layered.m_mean/global_m.m_mean).median())
assert np.allclose(layered.root_lp,global_m.root_lp)

# Endpoint checks and additional comparisons
ep=read(2)
cp=method(ep,'ortools_cpsat')
lb=method(ep,'cor_witness34')
assert cp.index.equals(lb.index) and cp.opt.all() and len(cp)==96
assert np.allclose(cp.xs(30,level='gamma').objective,1.5*cp.xs(0,level='gamma').objective)
assert (abs(lb.objective[lb.opt]-cp.objective[lb.opt])<1e-5).all()
assert (lb.best_bound<=cp.objective+1e-5).all() and (lb.objective>=cp.objective-1e-5).all()
path=read(7)
print('SGS paths: violated, improved',sum(path.sp2_path_cut_violation>1e-7),
      sum(path.root_lp_after_one_path_cut>path.root_lp+1e-7))
assert len(path)==48 and sum(path.sp2_path_cut_violation>1e-7)==2 and sum(path.root_lp_after_one_path_cut>path.root_lp+1e-7)==1
print('holdout')
for batch in [17,20,22]:
    for name,x in read(batch).groupby('method'):
        print(name)
        compare(all30.loc[x.index],x)
reverse=read(16)
one=method(read(9),'min_one').loc[reverse.index]
print('reversed deletion vs default')
compare(reverse,one)
print('alpha=0.5 proofs in subset',f.loc[reverse.index].opt.sum())
assert set(reverse.index)==set(read(13).index)
print('limits by NC, RF, RS')
print(plot.n.reshape(3,4,4))
print('mean of final gaps for both limited, median times for both optimal')
