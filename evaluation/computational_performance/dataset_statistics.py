"""Descriptive statistics for evaluation inputs"""
from pathlib import Path
from itertools import combinations
from statistics import mean
from collections import Counter
import argparse, csv, io
from Bio import Phylo

ROOT = Path(__file__).resolve().parents[2]
GROUPS = {'amphibians':170,'birds':100,'mammals':140,'sharks':100}

def paths(group):
    e = ROOT/'evaluation'
    return {'A':e/'parameter_k_evaluation'/f'{group}100.txt',
            'B':e/'completion_vs_pruning'/f'{group}{GROUPS[group]}.txt',
            'clustering':e/'clusters'/f'{group}_clusters5.txt',
            'reference':e/'completion_vs_pruning'/f'supertree_{group}.txt'}

def lines(path):
    return [line.strip() for line in path.read_text(encoding='utf-8-sig').splitlines() if line.strip()]

def leafset(newick):
    names = [x.name for x in Phylo.read(io.StringIO(newick), 'newick').get_terminals()]
    if None in names or len(names)!=len(set(names)):
        raise ValueError('Missing or duplicate leaf names')
    return set(names)

def measures(a,b):
    m,n=len(a&b),len(a|b)
    return m,n,m/n

def write_csv(path, rows):
    if not rows:return
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def summary(kind,group,sets,pairs,nominal):
    # pairs are eligible comparison or completion tasks, as labeled
    def agg(prefix,values):
        return {prefix+'_min':min(values),prefix+'_max':max(values),prefix+'_mean':round(mean(values),4)} if values else {prefix+'_min':'',prefix+'_max':'',prefix+'_mean':''}
    return dict(dataset=kind,group=group,trees=len(sets),nominal_pairs=nominal,eligible_pairs=len(pairs),
        **agg('input_leaves',[len(s) for s in sets]),
        **agg('union',[p[1] for p in pairs]),**agg('common',[p[0] for p in pairs]),**agg('overlap',[p[2] for p in pairs]))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,default=Path(__file__).parent/'results');a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    rows=[];bins=[];counts=[]
    for g in GROUPS:
        pp=paths(g);ref=leafset(lines(pp['reference'])[0])
        for kind in ('A','B','clustering'):
            sets=[leafset(t) for t in lines(pp[kind])]; allpairs=list(combinations(sets,2)); pairs=[]; rules=Counter();unique=0
            for x,y in allpairs:
                m,n,p=measures(x,y)
                if kind=='A' and not (m>=3 and .1<=p<=.9):continue
                if kind=='B' and not (.05<=p<.95 and len(x&ref)>=3 and len(y&ref)>=3):continue
                # clustering notebook calls kNCL on all pairs; flag invalid separately
                if kind=='clustering' and m<2:continue
                pairs.append((m,n,p))
                if kind=='A':
                    from math import isqrt
                    vals=[2,3,isqrt(m),(m+2)//2,m-1,m]; valid=[v for v in vals if 2<=v<=m]
                    rules['admissible_rule_calls']+=len(valid);unique+=len(set(valid))
            rows.append(summary(kind,g,sets,pairs,len(allpairs)))
            hist=Counter(round(p,1) for _,_,p in pairs)
            for p,c in sorted(hist.items()):bins.append(dict(dataset=kind,group=g,overlap_bin=p,eligible_pairs=c))
            if kind=='A':counts.append(dict(group=g,eligible_pairs=len(pairs),admissible_rule_calls=rules['admissible_rule_calls'],distinct_pair_k_configurations=unique))
            if kind=='B':
                eligible=[measures(x,ref) for x in sets if len(x&ref)>=3]
                # B completion actually runs on (input, supertree), not (input,input)
                r=summary('B_reference_completion',g,sets,eligible,len(sets));r['reference_leaves']=len(ref)
                rows.append(r)
    # uniform columns across rows
    for r in rows:r.setdefault('reference_leaves','')
    write_csv(a.out/'dataset_statistics.csv',rows);write_csv(a.out/'overlap_bins.csv',bins);write_csv(a.out/'a_k_counts.csv',counts)
    for r in rows: print(r['dataset'],r['group'],r['trees'],r['eligible_pairs'],f"{r['input_leaves_min']}–{r['input_leaves_max']}",f"{r['union_min']}–{r['union_max']}",r['union_mean'])

if __name__=='__main__':main()
