"""Analyze new biological runs and/or synthetic runs without repeating completion."""
import argparse,csv,hashlib,json,math,traceback,zipfile
from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations
import numpy as np
from accuracy_metrics import evaluate
HERE=Path(__file__).resolve().parent
METRICS=('placement','nrf','missing_nrmse','nrmse','bsd','mutual_bsd','mutual_rf','runtime_s')

def read(p):return json.loads(p.read_text(encoding='utf-8'))
def write(path,rows):
    rows=list(rows);cols=list(dict.fromkeys(k for r in rows for k in r))
    if not cols:cols=['no_records']
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(rows)

def close(a,b):return math.isclose(a,b,rel_tol=1e-9,abs_tol=1e-12)
def base(task,experiment,source):
    keys=('id','group','reference_id','reference_line','replicate','n','n1','n2','common','overlap','requested_overlap','strategy','k_rule','k','method','root_retained1','root_retained2','mask_attempts','missing_mean_topological_distance1','missing_mean_topological_distance2','donor_maximal_subtrees1','donor_maximal_subtrees2')
    b={k:task[k] for k in keys if k in task};b.update(experiment=experiment,source=source)
    if 'pair_id' not in task:
        payload=[task[k] for k in ('reference','tree1','tree2')];b['pair_id']=hashlib.sha256(json.dumps(payload).encode()).hexdigest()[:20]
    else:b['pair_id']=task['pair_id']
    b.setdefault('method','kncl');b.setdefault('strategy','random');b.setdefault('reference_id',b['pair_id']);return b

def records_bio(folder):
    m=read(folder/'manifest.json')
    for t in m['tasks']:
        p=folder/'runs'/f"{t['id']}.json";yield t,read(p) if p.exists() else None,'biological','biological'

def records_synthetic(path):
    if path.is_file():
        with zipfile.ZipFile(path) as z:
            files=set(z.namelist())
            for f in sorted(files):
                if not f.endswith('/manifest.json'):continue
                parent=f.rsplit('/',1)[0];m=json.loads(z.read(f))
                for t in m['tasks']:
                    if 'reference' not in t:continue
                    rp=f"{parent}/runs/{t['id']}.json";yield t,json.loads(z.read(rp)) if rp in files else None,parent.rsplit('/',1)[-1],'synthetic'
    else:
        for f in sorted(path.rglob('manifest.json')):
            for t in read(f)['tasks']:
                if 'reference' not in t:continue
                rp=f.parent/'runs'/f"{t['id']}.json";yield t,read(rp) if rp.exists() else None,f.parent.name,'synthetic'

def summarize(rows,fields):
    groups=defaultdict(list)
    for r in rows:groups[tuple(r.get(k,'') for k in fields)].append(r)
    for key,rs in sorted(groups.items()):
        d=dict(zip(fields,key));d.update(pairs=len(rs),references=len(set(r['reference_id'] for r in rs)))
        for metric in METRICS:
            vals=[r[metric] for r in rs if metric in r]
            if vals:
                q=np.quantile(vals,[.25,.5,.75]);d.update({f'{metric}_n':len(vals),f'{metric}_median':float(q[1]),f'{metric}_q1':float(q[0]),f'{metric}_q3':float(q[2]),f'{metric}_mean':float(np.mean(vals))})
        yield d

def comparisons(rows):
    """Paired comparisons; report ties and within-pair best-rule concordance."""
    g=defaultdict(dict)
    for r in rows:g[r['source'],r['pair_id']][r['k_rule']]=r
    pairs=[];choices=[]
    for (source,pid),rs in sorted(g.items()):
        for left,right in combinations([k for k in ('fixed3','default','all','rfplus') if k in rs],2):
            a,b=rs[left],rs[right]
            for metric in ('placement','nrf','missing_nrmse','mutual_bsd','runtime_s'):
                if metric not in a or metric not in b:continue
                if metric=='runtime_s' and ('rfplus' in (left,right) or a.get('runtime_scope')!=b.get('runtime_scope')):continue
                x,y=a[metric],b[metric];diff=y-x;win='tie' if close(x,y) else ('right' if (diff>0 if metric=='placement' else diff<0) else 'left')
                pairs.append(dict(source=source,pair_id=pid,reference_id=a['reference_id'],group=a['group'],n=a['n'],requested_overlap=a['requested_overlap'],strategy=a['strategy'],left=left,right=right,metric=metric,left_value=x,right_value=y,difference_right_minus_left=diff,winner=win,runtime_ratio_left_over_right=x/y if metric=='runtime_s' and y else ''))
        if not all(k in rs for k in ('fixed3','default','all')):continue
        ks={k:rs[k] for k in ('fixed3','default','all')};a=ks['default'];low=min(r['mutual_bsd'] for r in ks.values());chosen=[k for k,r in ks.items() if close(r['mutual_bsd'],low)]
        for metric in ('placement','nrf','missing_nrmse'):
            vals={k:r[metric] for k,r in ks.items()};best=(max if metric=='placement' else min)(vals.values());bestset=[k for k,v in vals.items() if close(v,best)];regret=[abs(vals[k]-best) for k in chosen]
            choices.append(dict(source=source,pair_id=pid,reference_id=a['reference_id'],group=a['group'],n=a['n'],requested_overlap=a['requested_overlap'],strategy=a['strategy'],metric=metric,mutual_bsd_best_rules='+'.join(chosen),reference_best_rules='+'.join(bestset),any_minimizer_best=bool(set(chosen)&set(bestset)),all_minimizers_best=set(chosen)<=set(bestset),min_regret=min(regret),max_regret=max(regret),default_regret=abs(vals['default']-best)))
    return pairs,choices

def comparison_summary(rows):
    g=defaultdict(list)
    for r in rows:
        for label in ('all',str(r['requested_overlap'])):
            g[r['source'],r['strategy'],label,r['left'],r['right'],r['metric']].append(r)
    for k,rs in sorted(g.items()):
        c=Counter(r['winner'] for r in rs);d=dict(zip(('source','strategy','overlap','left','right','metric'),k));d.update(pairs=len(rs),references=len(set(r['reference_id'] for r in rs)),left_better=c['left'],ties=c['tie'],right_better=c['right'],median_difference=float(np.median([r['difference_right_minus_left'] for r in rs])))
        if k[-1]=='runtime_s':d['median_runtime_ratio_left_over_right']=float(np.median([r['runtime_ratio_left_over_right'] for r in rs if r['runtime_ratio_left_over_right']!='']))
        yield d

def choice_summary(rows):
    g=defaultdict(list)
    for r in rows:g[r['source'],r['strategy'],r['metric']].append(r)
    for k,rs in sorted(g.items()):
        yield dict(zip(('source','strategy','metric'),k))|dict(pairs=len(rs),references=len(set(r['reference_id'] for r in rs)),any_minimizer_best=sum(r['any_minimizer_best'] for r in rs),all_minimizers_best=sum(r['all_minimizers_best'] for r in rs),median_default_regret=float(np.median([r['default_regret'] for r in rs])))

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--biological',type=Path);p.add_argument('--synthetic',type=Path,help='Original results-extended.zip or extracted results directory');p.add_argument('--out',type=Path,default=HERE/'results'/'analysis');a=p.parse_args()
    if not a.biological and not a.synthetic:p.error('Provide --biological and/or --synthetic')
    a.out.mkdir(parents=True,exist_ok=True);records=[]
    if a.biological:records.extend(records_bio(a.biological))
    if a.synthetic:records.extend(records_synthetic(a.synthetic))
    pair_rows=[];direction_rows=[];status=[];design={};seen=set()
    for t,r,experiment,source in records:
        b=base(t,experiment,source);st=b|dict(status='not_run' if r is None else r['status'])
        key=(source,t['id']);
        if key in seen:raise ValueError(f'Duplicate task ID: {key}')
        seen.add(key)
        if source=='biological':design[b['pair_id']]= {k:v for k,v in b.items() if k not in ('id','method','k_rule','k')}
        if r and r['status']=='ok':
            try:
                if r.get('id')!=t['id']:raise ValueError('Run ID mismatch')
                pair,dirs=evaluate(t,r,b['method']=='kncl');b.update(runtime_s=r['runtime_s'],runtime_scope=r.get('runtime_scope','kncl_core'));pair_rows.append(b|pair);direction_rows.extend(b|d for d in dirs)
            except Exception:st.update(status='validation_error',error=traceback.format_exc())
        elif r:st['error']=r.get('error','')
        status.append(st)
    write(a.out/'task_status.csv',status);write(a.out/'input_pair_design.csv',design.values());write(a.out/'pair_accuracy.csv',pair_rows);write(a.out/'direction_accuracy.csv',direction_rows)
    bio=[r for r in pair_rows if r['source']=='biological'];syn=[r for r in pair_rows if r['source']=='synthetic'];balanced=[r for r in syn if r['experiment'] in ('scalability_main','scalability_200')];large=[r for r in syn if r['n']>=250]
    write(a.out/'biological_summary.csv',summarize(bio,['strategy','requested_overlap','k_rule']));write(a.out/'biological_by_group.csv',summarize(bio,['group','strategy','requested_overlap','k_rule']));write(a.out/'synthetic_summary.csv',summarize(balanced,['requested_overlap','k_rule']));write(a.out/'synthetic_by_size.csv',summarize(syn,['n','requested_overlap','k_rule']));write(a.out/'synthetic_large.csv',summarize(large,['n','requested_overlap','k_rule']))
    # Summaries of paired effects for balanced synthetic and biological sets only.
    paired,choices=comparisons(bio+balanced);write(a.out/'paired_comparisons.csv',paired);write(a.out/'paired_summary.csv',comparison_summary(paired));write(a.out/'mutual_bsd_selection.csv',choices);write(a.out/'mutual_bsd_summary.csv',choice_summary(choices))
    # Matched removal-strategy comparisons per reference/overlap/k, not per inserted leaf.
    g=defaultdict(dict)
    for r in bio:g[r['reference_id'],r['requested_overlap'],r['k_rule']][r['strategy']]=r
    effects=[]
    for key,rs in sorted(g.items()):
        if not {'random','clustered'}<=rs.keys():continue
        x,y=rs['random'],rs['clustered'];d=dict(zip(('reference_id','requested_overlap','k_rule'),key))|dict(group=x['group'])
        for metric in ('placement','nrf','missing_nrmse','runtime_s'):
            if metric in x and metric in y:d[f'{metric}_clustered_minus_random']=y[metric]-x[metric]
        effects.append(d)
    write(a.out/'removal_strategy_effects.csv',effects)
    summary={f'{s}:{m}:{status}':count for (s,m,status),count in sorted(Counter((r['source'],r['method'],r['status']) for r in status).items())}
    (a.out/'analysis_status.json').write_text(json.dumps(summary,indent=2),encoding='utf-8');print(json.dumps(summary,indent=2));print(f'Validated {len(pair_rows)} pair/configurations, {len(direction_rows)} completed trees. See task_status.csv for exclusions.')
    if any(r['status']=='validation_error' for r in status):raise SystemExit('Validation errors detected. Inspect task_status.csv before using results.')
if __name__=='__main__':main()
