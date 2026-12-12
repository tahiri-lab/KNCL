"""Reproducible biological reference experiment for KNCL."""
import argparse, copy, hashlib, importlib.metadata, json, math, os, platform, random, subprocess, sys, time, traceback
from pathlib import Path
from itertools import combinations
from collections import Counter
import numpy as np
from accuracy_metrics import parse,names,masks,clades,distances

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
GROUPS={'amphibians':66,'birds':74,'mammals':58,'sharks':52}

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,d):
    p=Path(p);tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(d,indent=2,allow_nan=False),encoding='utf-8');tmp.replace(p)
def load(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def digest(d):return hashlib.sha256(json.dumps(d,sort_keys=True).encode()).hexdigest()[:20]
def rng_for(*args):return random.Random(int(hashlib.sha256(repr(args).encode()).hexdigest(),16))

def newick(t,topology=False):
    def walk(v):
        s=v.name if v.is_terminal() else '('+','.join(walk(c) for c in v.clades)+')'
        if not topology and v is not t.root:s+=':'+format(v.branch_length,'.17g')
        return s
    return walk(t.root)+';'

def restrict(ref,keep):
    """Prune to keep, suppress unary vertices and sum adjacent branch lengths."""
    t=copy.deepcopy(ref)
    def walk(v):
        if v.is_terminal():return v if v.name in keep else None
        v.clades=[c for ch in v.clades if (c:=walk(ch)) is not None]
        if not v.clades:return None
        if len(v.clades)==1:
            c=v.clades[0];c.branch_length=(v.branch_length or 0.)+c.branch_length;return c
        return v
    t.root=walk(t.root);t.root.branch_length=None;return t

def mean_within(D,idx,s):
    vals=[D[idx[a],idx[b]] for a,b in combinations(sorted(s),2)]
    return float(np.mean(vals)) if vals else 0.

def maximal_missing_clades(t,missing):
    def walk(v):
        if set(x.name for x in v.get_terminals())<=missing:return 1
        return sum(walk(c) for c in v.clades)
    return walk(t.root)

def plan(args):
    tasks=[];sources={};ref_records=[]
    for group,n_expected in GROUPS.items():
        path=ROOT/'evaluation'/'parameter_k_evaluation'/f'{group}100.txt'
        lines=[x.strip() for x in path.read_text(encoding='utf-8-sig').splitlines() if x.strip()]
        sources[group]={'path':str(path.relative_to(ROOT)),'sha256':sha(path),'count':len(lines)}
        # Sample fixed indices without inspecting accuracy or topology; identical in pilot/full.
        selected=rng_for(args.seed,group,'reference').sample(range(len(lines)),args.references_per_group)
        for rep,line_index in enumerate(selected,1):
            ref=parse(lines[line_index]);taxa=sorted(names(ref));n=len(taxa)
            if n!=n_expected or any(len(v.clades)!=2 for v in ref.get_nonterminals()):raise ValueError(f'Unexpected reference {group} line {line_index+1}')
            if any(v.branch_length is None or not math.isfinite(v.branch_length) or v.branch_length<=0 for v in ref.find_clades() if v is not ref.root):raise ValueError('Invalid reference edge length')
            if any(not x or any(c in x for c in " ,():;[]'\t\n") for x in taxa):raise ValueError('Unsupported Newick label')
            idx={x:i for i,x in enumerate(taxa)};D=distances(ref,idx,unit=True);R=distances(ref,idx);sides=[names(type(ref)(root=c)) for c in ref.root.clades]
            refid=f'{group}_{line_index+1:03d}';ref_records.append(dict(group=group,reference_id=refid,line=line_index+1,n=n,reference=newick(ref)))
            for p in (.2,.5,.8):
                m=round(n*p);a_size=(n-m)//2;b_size=n-m-a_size
                for strategy in ('random','clustered'):
                    rng=rng_for(args.seed,refid,p,strategy);whole=set(taxa)
                    # Reserve one common anchor in each root child; same rule in both strategies.
                    anchor_rng=rng_for(args.seed,refid,p,'root_anchors');anchors={anchor_rng.choice(sorted(side)) for side in sides}
                    pool=whole-anchors
                    for attempt in range(1,10001):
                        first_size,second_size=(a_size,b_size) if rng.random()<.5 else (b_size,a_size)
                        if strategy=='random':
                            order=sorted(pool);rng.shuffle(order);first=set(order[:first_size]);second=set(order[first_size:first_size+second_size]);foci=[]
                        else:
                            def neighborhood(pool,size):
                                pool=sorted(pool);focal=rng.choice(pool);rng.shuffle(pool);pool.sort(key=lambda x:D[idx[focal],idx[x]])
                                return set(pool[:size]),focal
                            first,f1=neighborhood(pool,first_size);second,f2=neighborhood(pool-first,second_size);foci=[f1,f2]
                        missing1,missing2=(first,second) if first_size==a_size else (second,first)
                        if a_size==b_size and rng.random()<.5:missing1,missing2=missing2,missing1
                        keep1,keep2=whole-missing1,whole-missing2
                        if all(keep&s for keep in (keep1,keep2) for s in sides):break
                    else:raise RuntimeError(f'No root-preserving mask for {refid} {p} {strategy}')
                    t1,t2=restrict(ref,keep1),restrict(ref,keep2)
                    for tree,keep in ((t1,keep1),(t2,keep2)):
                        assert names(tree)==keep and len(tree.root.clades)==2
                        ids=[idx[x] for x in sorted(keep)];mask=sum(1<<i for i in ids)
                        assert clades(masks(tree,idx),mask)==clades(masks(ref,idx),mask)
                        assert np.allclose(distances(tree,idx)[np.ix_(ids,ids)],R[np.ix_(ids,ids)],rtol=1e-10,atol=1e-9)
                    assert len(keep1&keep2)==m and keep1|keep2==whole
                    base=dict(dataset='biological_reference',group=group,reference_id=refid,reference_line=line_index+1,replicate=rep,n=n,n1=len(keep1),n2=len(keep2),common=m,requested_overlap=p,overlap=m/n,strategy=strategy,root_retained1=True,root_retained2=True,mask_attempts=attempt,reserved_common_anchors=sorted(anchors),first_selected_foci=foci,missing1=sorted(missing1),missing2=sorted(missing2),missing_mean_topological_distance1=mean_within(D,idx,missing1),missing_mean_topological_distance2=mean_within(D,idx,missing2),donor_maximal_subtrees1=maximal_missing_clades(t2,missing1),donor_maximal_subtrees2=maximal_missing_clades(t1,missing2),reference=newick(ref),tree1=newick(t1),tree2=newick(t2))
                    base['pair_id']=digest(base)
                    for method,k_rule,k in [('kncl','fixed3',3),('kncl','default',(m+2)//2),('kncl','all',m),('rfplus','rfplus',None)]:
                        d=base|dict(method=method,k_rule=k_rule,k=k);d['id']=digest(d);tasks.append(d)
    return dict(seed=args.seed,references_per_group=args.references_per_group,sources=sources,references=ref_records,tasks=tasks)

def env(method,rf):
    import psutil
    packages={}
    for p in ('ete3','numpy','scipy','biopython','six','psutil'):
        try:packages[p]=importlib.metadata.version(p)
        except importlib.metadata.PackageNotFoundError:packages[p]=None
    return dict(method=method,python=sys.version,platform=platform.platform(),processor=platform.processor(),physical_cpus=psutil.cpu_count(logical=False),logical_cpus=os.cpu_count(),ram_bytes=psutil.virtual_memory().total,packages=packages,kncl_sha256=sha(ROOT/'kncl.py'),benchmark_sha256=sha(__file__),metrics_sha256=sha(HERE/'accuracy_metrics.py'),rfplus_sha256=sha(rf) if rf else None,hash_seed=0,execution='sequential subprocesses')

def worker(inp,out):
    d=load(inp);r={'id':d['id'],'status':'error','runtime_scope':'kncl_core'}
    try:
        sys.path.insert(0,str(ROOT));from ete3 import Tree;from kncl import kNCL
        t1,t2=Tree(d['tree1'],format=1),Tree(d['tree2'],format=1)
        start=time.perf_counter();c1,c2=kNCL(t1,t2,d['k']);r['runtime_s']=time.perf_counter()-start
        r.update(completed1=c1.write(format=1,dist_formatter='%.17g'),completed2=c2.write(format=1,dist_formatter='%.17g'),status='ok')
    except Exception:r['error']=traceback.format_exc()
    dump(out,r)

def execute(args,manifest,out):
    methods=['kncl','rfplus'] if args.method=='both' else [args.method]
    import ete3 # Fail early, not one error per task.
    rf=args.rfplus_script.resolve() if args.rfplus_script else None
    if 'rfplus' in methods and (not rf or not rf.is_file()):raise SystemExit('Provide --rfplus-script PATH to upstream RF+.py')
    (out/'runs').mkdir(exist_ok=True);(out/'rfplus_io').mkdir(exist_ok=True)
    for method in methods:
        e=env(method,rf if method=='rfplus' else None);ep=out/f'environment_{method}.json'
        if ep.exists() and load(ep)!=e:raise SystemExit(f'{ep.name} differs; use a new results directory')
        if not ep.exists():dump(ep,e)
        ts=[t for t in manifest['tasks'] if t['method']==method];ts=ts[:args.limit] if args.limit else ts
        for i,t in enumerate(ts,1):
            dest=out/'runs'/f"{t['id']}.json"
            if dest.exists() and (load(dest)['status']=='ok' or not args.retry_failed):continue
            if dest.exists():
                hist=out/'retry_history';hist.mkdir(exist_ok=True);dump(hist/f"{t['id']}_{time.time_ns()}.json",load(dest))
            print(f"{method} {i}/{len(ts)} {t['group']} {t['reference_id']} p={t['requested_overlap']} {t['strategy']} {t['k_rule']} k={t['k']}",flush=True)
            try:
                if method=='kncl':
                    inp=out/'current_task.json';dump(inp,t);tmp=out/'worker_result.json';tmp.unlink(missing_ok=True)
                    proc=subprocess.run([sys.executable,str(Path(__file__).resolve()),'_worker',str(inp),str(tmp)],timeout=args.timeout or None,capture_output=True,text=True,env=dict(os.environ,PYTHONHASHSEED='0'))
                    if proc.returncode or not tmp.exists():raise RuntimeError(proc.stderr[-8000:] or proc.stdout[-8000:])
                    r=load(tmp);tmp.unlink()
                else:
                    inp=out/'rfplus_io'/f"{t['id']}_input.newick";rfout=out/'rfplus_io'/f"{t['id']}_output.txt";rfout.unlink(missing_ok=True)
                    inp.write_text(newick(parse(t['tree1']),True)+'\n'+newick(parse(t['tree2']),True)+'\n',encoding='utf-8')
                    start=time.perf_counter();proc=subprocess.run([sys.executable,str(rf),'-i',str(inp),'-o',str(rfout)],timeout=args.timeout or None,capture_output=True,text=True,env=dict(os.environ,PYTHONHASHSEED='0'));elapsed=time.perf_counter()-start
                    if proc.returncode or not rfout.exists():raise RuntimeError(proc.stderr[-8000:] or proc.stdout[-8000:])
                    raw=rfout.read_text(encoding='utf-8');trees=[s.strip() for s in raw.splitlines() if s.strip().startswith('(') and s.strip().endswith(';')]
                    if len(trees)!=2:raise RuntimeError(f'Expected two RF+ output trees, got {len(trees)}')
                    r=dict(id=t['id'],status='ok',completed1=trees[0],completed2=trees[1],runtime_s=elapsed,runtime_scope='rfplus_cli_including_startup_io')
            except subprocess.TimeoutExpired:r=dict(id=t['id'],status='timeout',timeout_s=args.timeout)
            except Exception:r=dict(id=t['id'],status='error',error=traceback.format_exc())
            # Retain every result, including failures; accuracy checks in analyze_accuracy.py.
            dump(dest,r);print(f"  {r['status']} {r.get('runtime_s','')} s",flush=True)
    (out/'current_task.json').unlink(missing_ok=True)

def main():
    if len(sys.argv)>1 and sys.argv[1]=='_worker':worker(sys.argv[2],sys.argv[3]);return
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,default=HERE/'results'/'biological');p.add_argument('--seed',type=int,default=20261127);p.add_argument('--references-per-group',type=int,default=5);p.add_argument('--limit',type=int,default=0,help='First N tasks PER METHOD; same manifest, resume without --limit');p.add_argument('--timeout',type=float,default=1800);p.add_argument('--method',choices=['kncl','rfplus','both'],default='kncl');p.add_argument('--rfplus-script',type=Path);p.add_argument('--retry-failed',action='store_true');p.add_argument('--plan-only',action='store_true');a=p.parse_args()
    if not 1<=a.references_per_group<=100 or a.limit<0 or a.timeout<0:p.error('Invalid argument')
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=True);m=plan(a);mp=out/'manifest.json'
    if mp.exists() and load(mp)!=m:raise SystemExit('Manifest differs; use a new output directory')
    if not mp.exists():dump(mp,m)
    print(f"Manifest: {len(m['references'])} references; {len(m['tasks'])//4} input pairs; {len(m['tasks'])*3//4} k-NCL and {len(m['tasks'])//4} optional RF+ tasks.",flush=True)
    if not a.plan_only:execute(a,m,out)
if __name__=='__main__':main()
