"""Sequential benchmarks for the kNCL implementation.
"""
from pathlib import Path
from collections import defaultdict
from itertools import combinations
from statistics import median, mean
import argparse, hashlib, importlib.metadata, json, os, platform, random
import subprocess, sys, time, traceback
from dataset_statistics import ROOT, GROUPS, paths, lines, leafset, measures, write_csv

sys.path.insert(0,str(ROOT))

def digest(data):
    return hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()[:20]

def environment():
    import psutil
    packages={}
    for p in ('ete3','psutil','numpy','scipy','biopython','six'):
        try:packages[p]=importlib.metadata.version(p)
        except importlib.metadata.PackageNotFoundError:packages[p]=None
    return dict(python=sys.version,platform=platform.platform(),processor=platform.processor(),
        machine=platform.machine(),logical_cpus=os.cpu_count(),physical_cpus=psutil.cpu_count(logical=False),
        ram_bytes=psutil.virtual_memory().total,packages=packages,
        kncl_sha256=hashlib.sha256((ROOT/'kncl.py').read_bytes()).hexdigest(),
        benchmark_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        hash_seed='0 in worker',execution='sequential fresh subprocess per task')

def task(kind,g,i,j,t1,t2,k,**extra):
    a,b=leafset(t1),leafset(t2);m,n,p=measures(a,b)
    if not 2<=k<=m:raise ValueError('invalid k')
    d=dict(dataset=kind,group=g,i=i,j=j,n1=len(a),n2=len(b),n=n,common=m,overlap=p,k=k,
           tree1=t1,tree2=t2,**extra)
    d['id']=digest(d);return d

def biological(args):
    rng=random.Random(args.seed);tasks=[]
    for g in GROUPS:
        pp=paths(g)
        for kind in ('A','clustering'):
            trees=lines(pp[kind]);sets=list(map(leafset,trees));bins=defaultdict(list)
            for i,j in combinations(range(len(trees)),2):
                m,n,p=measures(sets[i],sets[j]);
                if m<2 or (kind=='A' and not(m>=3 and .1<=p<=.9)):continue
                bins[round(p,1)].append((i,j,m))
            for b,pairs in sorted(bins.items()):
                limit=args.per_bin if kind=='A' else args.cluster_per_bin
                for i,j,m in rng.sample(pairs,min(limit,len(pairs))):
                    tasks.append(task(kind,g,i+1,j+1,trees[i],trees[j],(m+2)//2,overlap_bin=b,k_rule='default'))
        ref=lines(pp['reference'])[0];rs=leafset(ref);trees=lines(pp['B'])
        valid=[(i,t) for i,t in enumerate(trees) if len(leafset(t)&rs)>=3]
        for i,t in rng.sample(valid,min(args.b_per_group,len(valid))):
            m=len(leafset(t)&rs)
            tasks.append(task('B_reference_completion',g,i+1,'supertree',t,ref,(m+2)//2,k_rule='default'))
    return tasks

def synthetic(args):
    from ete3 import Tree
    rng=random.Random(args.seed);tasks=[]
    def newick(t):return t.write(format=1,dist_formatter='%.17g')
    for n in args.sizes:
        for p in args.overlaps:
            m=round(n*p)
            if not 3<=m<n:raise ValueError('Require 3 <= round(n*p) < n')
            for r in range(args.replicates):
                # Uniform random pair merging, independent positive exponential edge lengths.
                names=[f'L{i:05d}' for i in range(n)];nodes=[]
                for name in names:
                    t=Tree();t.name=name;nodes.append(t)
                while len(nodes)>1:
                    i,j=sorted(rng.sample(range(len(nodes)),2),reverse=True)
                    a,b=nodes.pop(i),nodes.pop(j);t=Tree()
                    for child in (a,b):child.dist=max(1e-6,rng.expovariate(1));t.add_child(child)
                    nodes.append(t)
                ref=nodes[0];root_sides=[set(c.get_leaf_names()) for c in ref.children]
                rng.shuffle(names);common=names[:m];remaining=names[m:];cut=len(remaining)//2
                a=set(common+remaining[:cut]);b=set(common+remaining[cut:]);t1,t2=ref.copy(),ref.copy()
                t1.prune(sorted(a),preserve_branch_length=True);t2.prune(sorted(b),preserve_branch_length=True)
                s1,s2=newick(t1),newick(t2);sr=newick(ref)
                # Identical numerical k values are run once, with all matching labels retained.
                kvals=defaultdict(list)
                for label,k in [('fixed3',3),('default',(m+2)//2),('all',m)]:kvals[k].append(label)
                for k,labels in kvals.items():
                    tasks.append(task('synthetic','random_pair_merge',r+1,r+1,s1,s2,k,
                      k_rule='+'.join(labels),requested_overlap=p,replicate=r+1,reference=sr,
                      root_retained1=all(a&side for side in root_sides),root_retained2=all(b&side for side in root_sides)))
    return tasks

def peak_bytes(proc):
    if os.name=='nt':return proc.memory_info().peak_wset
    import resource
    value=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(value if sys.platform=='darwin' else value*1024)

def install_profile(kncl):
    # Exclusive wall times across selected entry points; nested wrapped calls subtracted.
    from functools import wraps
    totals=defaultdict(float);calls=defaultdict(int);stack=[]
    def instrument(owner,attr,label):
        original=getattr(owner,attr)
        @wraps(original)
        def wrapper(*a,**kw):
            start=time.perf_counter();stack.append(0.)
            try:return original(*a,**kw)
            finally:
                elapsed=time.perf_counter()-start;child=stack.pop();totals[label]+=max(0.,elapsed-child);calls[label]+=1
                if stack:stack[-1]+=elapsed
        setattr(owner,attr,wrapper)
    for attr,label in [('ensure_unique_internal_node_names','setup_naming'),('common_order_and_index','common_leaf_identification'),
        ('find_distinct_leaves','distinct_leaf_identification'),('findSD','maximal_subtree_identification'),
        ('assign_edge_ranks','original_branch_ranking'),('compute_global_adjustment_rate','global_adjustment'),
        ('scale_subtree','subtree_scaling'),('get_k_nearest_common_leaves','nearest_leaf_selection'),
        ('compute_leaf_based_adjustment_rate','leaf_adjustment'),('find_optimal_insertion_point','attachment_optimization'),
        ('insert_subtree_at_point','subtree_insertion'),('_refresh_name_cache','name_cache_refresh')]:instrument(kncl,attr,label)
    instrument(kncl.DistOracle,'__init__','distance_oracle_construction')
    return totals,calls

def worker(task_path,out_path,profile):
    d=json.loads(Path(task_path).read_text(encoding='utf-8'));out={k:v for k,v in d.items() if k not in ('tree1','tree2','reference')}
    out['profile']=profile
    try:
        import psutil,kncl
        from ete3 import Tree
        t1,t2=Tree(d['tree1'],format=1),Tree(d['tree2'],format=1)
        proc=psutil.Process();common=set(t1.get_leaf_names())&set(t2.get_leaf_names())
        if profile:totals,calls=install_profile(kncl)
        import gc;gc.collect()
        out['rss_before_bytes']=proc.memory_info().rss;out['peak_before_bytes']=peak_bytes(proc)
        start=time.perf_counter();c1,c2=kncl.kNCL(t1,t2,d['k']);out['runtime_s']=time.perf_counter()-start
        out['peak_rss_bytes']=peak_bytes(proc);out['rss_after_bytes']=proc.memory_info().rss
        out['peak_increase_bytes']=max(0,out['peak_rss_bytes']-out['peak_before_bytes'])
        if profile:
            out['components_s']=dict(totals);out['component_calls']=dict(calls)
            out['components_s']['other']=max(0.,out['runtime_s']-sum(totals.values()))
        # Count maximal subtrees outside the timed/memory-measured region.
        out['q1']=len(kncl.findSD(t1.copy(),set(t1.get_leaf_names())-common));out['q2']=len(kncl.findSD(t2.copy(),set(t2.get_leaf_names())-common));out['q']=out['q1']+out['q2']
        expected=set(t1.get_leaf_names())|set(t2.get_leaf_names())
        out['complete1']=set(c1.get_leaf_names())==expected and len(c1.get_leaf_names())==len(expected)
        out['complete2']=set(c2.get_leaf_names())==expected and len(c2.get_leaf_names())==len(expected)
        out['status']='ok' if out['complete1'] and out['complete2'] else 'incomplete'
        # Save full-precision completions after measurements, for subsequent accuracy evaluation.
        if not profile:
            out['completed1']=c1.write(format=1,dist_formatter='%.17g');out['completed2']=c2.write(format=1,dist_formatter='%.17g')
    except Exception:
        out['status']='error';out['error']=traceback.format_exc()
    Path(out_path).write_text(json.dumps(out,indent=2),encoding='utf-8')

def summarize(out):
    rows=[];components=[]
    for p in sorted((out/'runs').glob('*.json')):
        d=json.loads(p.read_text(encoding='utf-8'));rows.append({k:v for k,v in d.items() if k not in ('completed1','completed2','components_s','component_calls')})
        if d.get('components_s') and d['status']=='ok':
            for label,t in d['components_s'].items():components.append(dict(id=d['id'],dataset=d['dataset'],group=d['group'],component=label,seconds=t,calls=d.get('component_calls',{}).get(label,'')))
    # heterogeneous fields (errors, synthetic, profile)
    def save(name,rs):
        if not rs:return
        cols=list(dict.fromkeys(k for r in rs for k in r));write_csv(out/name,[{k:r.get(k,'') for k in cols} for r in rs])
    save('raw_measurements.csv',rows);save('profile_components.csv',components)
    buckets=defaultdict(list)
    for r in rows:
        if r.get('profile'):continue
        if r['dataset']=='synthetic':
            for label in r['k_rule'].split('+'):buckets[(r['dataset'],r['group'],r['n'],r['requested_overlap'],label)].append(r)
        else:buckets[(r['dataset'],r['group'],'','','default')].append(r)
    rs=[]
    for key,rr in sorted(buckets.items()):
        ok=[r for r in rr if r['status']=='ok'];d=dict(zip(('dataset','group','n','overlap','k_rule'),key));d.update(attempts=len(rr),ok=len(ok),failed=len(rr)-len(ok))
        if ok:
            t=[r['runtime_s'] for r in ok];mem=[r['peak_rss_bytes']/2**20 for r in ok];inc=[r['peak_increase_bytes']/2**20 for r in ok]
            d.update(mean_union=mean(r['n'] for r in ok),mean_q=mean(r['q'] for r in ok),mean_s=mean(t),median_s=median(t),min_s=min(t),max_s=max(t),median_peak_MiB=median(mem),max_peak_MiB=max(mem),median_peak_increase_MiB=median(inc))
        rs.append(d)
    save('summary.csv',rs)
    if components:
        totals=defaultdict(float)
        for c in components:totals[c['component']]+=c['seconds']
        denom=sum(totals.values());save('profile_summary.csv',[dict(component=k,seconds=v,share_pct=100*v/denom if denom else 0.) for k,v in sorted(totals.items(),key=lambda x:-x[1])])

def main():
    if len(sys.argv)>1 and sys.argv[1]=='_worker':worker(sys.argv[2],sys.argv[3],sys.argv[4]=='1');return
    ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['biological','synthetic','profile']);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--seed',type=int,default=20261125)
    ap.add_argument('--per-bin',type=int,default=10);ap.add_argument('--cluster-per-bin',type=int,default=5);ap.add_argument('--b-per-group',type=int,default=10)
    ap.add_argument('--sizes',type=int,nargs='+',default=[100,250,500,1000]);ap.add_argument('--overlaps',type=float,nargs='+',default=[.2,.5,.8]);ap.add_argument('--replicates',type=int,default=5)
    ap.add_argument('--timeout',type=float,default=1800,help='Per task seconds, including process startup; 0 disables');ap.add_argument('--limit',type=int,default=0,help='Only run first N tasks (pilot); later resume without limit');ap.add_argument('--retry-failed',action='store_true');a=ap.parse_args()
    if min(a.per_bin,a.cluster_per_bin,a.b_per_group)<0 or a.replicates<1 or a.timeout<0 or a.limit<0:ap.error('Invalid nonnegative setting')
    import ete3 # fail early if dependency unavailable
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=True);(out/'runs').mkdir(exist_ok=True);(out/'tasks').mkdir(exist_ok=True)
    env=environment();meta=out/'environment.json'
    if meta.exists() and json.loads(meta.read_text())!=env:raise SystemExit('Environment or code changed; use a new --out directory.')
    meta.write_text(json.dumps(env,indent=2),encoding='utf-8')
    if a.mode=='profile':a.per_bin=1;a.cluster_per_bin=0;a.b_per_group=0
    tasks=synthetic(a) if a.mode=='synthetic' else biological(a)
    manifest=out/'manifest.json';plan=dict(mode=a.mode,tasks=tasks)
    if manifest.exists() and json.loads(manifest.read_text())!=plan:raise SystemExit('Task plan changed; use a new --out directory.')
    manifest.write_text(json.dumps(plan,indent=2),encoding='utf-8')
    envp=dict(os.environ,PYTHONHASHSEED='0');selected=tasks[:a.limit] if a.limit else tasks
    for idx,d in enumerate(selected,1):
        p=out/'runs'/f"{d['id']}.json";inp=out/'tasks'/f"{d['id']}.json"
        if p.exists():
            old=json.loads(p.read_text());
            if not a.retry_failed or old['status']=='ok':continue
        inp.write_text(json.dumps(d),encoding='utf-8');temp=p.with_suffix('.tmp');temp.unlink(missing_ok=True)
        print(f"{idx}/{len(selected)} {d['dataset']} {d['group']} n={d['n']} k={d['k']}",flush=True)
        try:
            proc=subprocess.run([sys.executable,str(Path(__file__).resolve()),'_worker',str(inp),str(temp),'1' if a.mode=='profile' else '0'],env=envp,timeout=a.timeout or None,capture_output=True,text=True)
            if proc.returncode!=0 or not temp.exists():raise RuntimeError(proc.stderr[-4000:])
            temp.replace(p)
        except (subprocess.TimeoutExpired,RuntimeError) as exc:
            status='timeout' if isinstance(exc,subprocess.TimeoutExpired) else 'error'
            err={k:v for k,v in d.items() if k not in ('tree1','tree2','reference')};err.update(status=status,error=str(exc),profile=a.mode=='profile');p.write_text(json.dumps(err),encoding='utf-8')
        summarize(out)
    summarize(out)

if __name__=='__main__':main()
