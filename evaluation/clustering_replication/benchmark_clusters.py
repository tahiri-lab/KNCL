"""Controlled replicated clustering benchmark."""
import argparse, copy, csv, hashlib, itertools as it, json, math, os, random, subprocess, sys, tempfile, time, platform, importlib.metadata
from pathlib import Path
import numpy as np
from Bio import Phylo
from io import StringIO
from tree_metrics import parse, names, masks, clades, distances
HERE=Path(__file__).resolve().parent
GROUPS=('amphibians','birds','mammals','sharks')
METHODS=('RF(+)','RF(k-NCL)','BSD(k-NCL)','RF(-)','BSD(-)')
CONDITIONS={'reference':(1,.05),'strong_topology':(5,.05),'strong_lengths':(1,.20)}
def dump(path,obj):
    tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(obj,allow_nan=False,indent=2),encoding='utf-8');tmp.replace(path)
def read(path):return json.loads(path.read_text(encoding='utf-8'))
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def nw(t):
    s=StringIO();Phylo.write(t,s,'newick',format_branch_length='%1.17g');return s.getvalue().strip()
def seed_for(*xs):return int.from_bytes(hashlib.sha256(repr(xs).encode()).digest()[:8],'big')
def rf(a,b,keep):
    idx={x:i for i,x in enumerate(sorted(names(a)|names(b)))};k=sum(1<<idx[x] for x in keep)
    return len(clades(masks(a,idx),k)^clades(masks(b,idx),k))
def bsd(a,b,keep):
    idx={x:i for i,x in enumerate(sorted(names(a)|names(b)))};ids=[idx[x] for x in sorted(keep)]
    delta=(distances(a,idx)-distances(b,idx))[np.ix_(ids,ids)]
    return float(np.linalg.norm(delta[np.triu_indices(len(ids),1)]))
def nni_versions(base,seed):
    """Five accepted rooted NNI moves, avoiding repeated rooted clade states."""
    rng=random.Random(seed);t=copy.deepcopy(base);idx={x:i for i,x in enumerate(sorted(names(t)))}
    seen={frozenset(masks(t,idx))};versions={}
    for step in range(1,6):
        for attempt in range(1000):
            edges=[(p,c) for p in t.get_nonterminals() for c in p.clades if len(p.clades)==2 and len(c.clades)==2]
            p,c=rng.choice(edges);i=p.clades.index(c);j=rng.randrange(2);a=p.clades[1-i];b=c.clades[j]
            p.clades[1-i]=b;c.clades[j]=a
            sig=frozenset(masks(t,idx))
            if sig not in seen:seen.add(sig);break
            p.clades[1-i]=a;c.clades[j]=b
        else:raise ValueError('Could not generate distinct NNI state')
        if step in (1,5):versions[step]=copy.deepcopy(t)
    return versions
def perturb_lengths(t,sigma,seed):
    t=copy.deepcopy(t);rng=random.Random(seed)
    for c in t.find_clades(order='preorder'):
        if c is not t.root:c.branch_length*=math.exp(sigma*rng.gauss(0,1))
    return t
def plan(repo,reps,seed):
    datasets=[];sources={};perturbations=[]
    for g in GROUPS:
        p=repo/'data'/f'{g}_trees.txt';sources[g]=dict(path=str(p.relative_to(repo)),sha256=sha(p))
        lines=[s.strip() for s in p.read_text(encoding='utf-8').splitlines() if s.strip()];pools={}
        for i,s in enumerate(lines):
            t=parse(s);key=tuple(sorted(names(t)))
            if any(len(c.clades)!=2 for c in t.get_nonterminals()) or any(c.branch_length is None or c.branch_length<=0 for c in t.find_clades() if c is not t.root):raise ValueError(f'Invalid base {g} {i+1}')
            pools.setdefault(key,[]).append(i)
        keys=sorted(pools);sets=[set(k) for k in keys]
        combos=[c for c in it.combinations(range(len(keys)),5) if all(.1<=len(sets[i]&sets[j])/len(sets[i]|sets[j])<=.9 for i,j in it.combinations(c,2))]
        if not combos:raise ValueError(f'No eligible base combination {g}')
        sources[g].update(n_trees=len(lines),n_taxon_sets=len(keys),eligible_combinations=len(combos))
        for rep in range(1,reps+1):
            rs=seed_for(seed,g,rep);rng=random.Random(rs);combo=rng.choice(combos);rows=[rng.choice(pools[keys[i]]) for i in combo];trees={c:[] for c in CONDITIONS}
            for cluster,row in enumerate(rows):
                base=parse(lines[row]);leaves=names(base);n=len(leaves)
                for c in CONDITIONS:trees[c].append(nw(base))
                for variant in range(1,5):
                    ts=seed_for(rs,cluster,variant,'NNI');bs=seed_for(rs,cluster,variant,'length');versions=nni_versions(base,ts)
                    for condition,(moves,sigma) in CONDITIONS.items():
                        t=perturb_lengths(versions[moves],sigma,bs);assert names(t)==leaves
                        idx={x:i for i,x in enumerate(sorted(leaves))};D=distances(base,idx);E=distances(t,idx);iu=np.triu_indices(n,1)
                        perturbations.append(dict(group=g,rep=rep,condition=condition,cluster=cluster+1,variant=variant,base_line=row+1,nni=moves,sigma=sigma,topology_seed=ts,length_seed=bs,realized_nrf=rf(base,t,leaves)/(2*(n-2)),realized_path_nrmse=float(np.sqrt(np.mean((D[iu]-E[iu])**2))/D[iu].mean())))
                        trees[condition].append(nw(t))
            for c,ts in trees.items():datasets.append(dict(id=f'{g}_{rep:02d}_{c}',group=g,rep=rep,condition=c,seed=rs,base_lines=[r+1 for r in rows],trees=ts))
    return dict(seed=seed,replicates=reps,conditions=CONDITIONS,sources=sources,datasets=datasets,perturbations=perturbations)
def topology_newick(t):
    def node(c):return c.name if c.is_terminal() else '('+','.join(node(x) for x in c.clades)+')'
    return node(t.root)+';'
def rfplus(a,b,script,timeout):
    with tempfile.TemporaryDirectory() as td:
        inp=Path(td)/'input.newick';out=Path(td)/'output.txt';inp.write_text(topology_newick(a)+'\n'+topology_newick(b)+'\n',encoding='utf-8')
        proc=subprocess.run([sys.executable,str(script),'-i',str(inp),'-o',str(out)],capture_output=True,text=True,timeout=timeout,env=dict(os.environ,PYTHONHASHSEED='0'))
        if proc.returncode or not out.exists():raise RuntimeError(proc.stderr[-2000:] or proc.stdout[-2000:])
        ts=[parse(s.strip()) for s in out.read_text(encoding='utf-8').splitlines() if s.strip().startswith('(') and s.strip().endswith(';')]
        if len(ts)!=2 or any(names(t)!=names(a)|names(b) for t in ts):raise ValueError('RF+ returned unexpected trees or leaf sets')
        return rf(*ts,names(a)|names(b))
def pair(a,b,kncl,ete,script,timeout):
    A,B=names(a),names(b);U=A|B;C=A&B
    if len(C)<2:raise ValueError('Fewer than two common taxa')
    if A==B: # both methods require no missing-taxon insertions; binary inputs
        r=rf(a,b,C);d=bsd(a,b,C);return [r,r,d,r,d]
    x,y=kncl(ete(nw(a),format=1),ete(nw(b),format=1),(len(C)+2)//2)
    x,y=[parse(t.write(format=1,dist_formatter='%.17g')) for t in (x,y)]
    if names(x)!=U or names(y)!=U:raise ValueError('k-NCL returned incomplete taxon sets')
    for o,t,K in ((a,x,A),(b,y,B)):
        if rf(o,t,K)!=0 or bsd(o,t,K)>1e-6*max(1.,bsd(o,o,K),sum(v.branch_length or 0 for v in o.find_clades())):raise ValueError('k-NCL preservation check failed')
    return [rfplus(a,b,script,timeout),rf(x,y,U),bsd(x,y,U),rf(a,b,C),bsd(a,b,C)]
def scores(m):
    labels=np.repeat(np.arange(5),5);s=[]
    for i in range(25):
        own=(labels==labels[i]);own[i]=False;a=m[i,own].mean();b=min(m[i,labels==g].mean() for g in range(5) if g!=labels[i]);s.append((b-a)/max(a,b) if max(a,b)>0 else 0.)
    within=m[(labels[:,None]==labels[None,:])&np.triu(np.ones((25,25),bool),1)];between=m[labels[:,None]!=labels[None,:]]
    if within.max()==0:raise ValueError('Dunn denominator zero; report separately, do not impute')
    return float(np.mean(s)),float(between.min()/within.max())
def write_csv(path,rows):
    if not rows:return
    with path.open('w',newline='',encoding='utf-8') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def run_dataset(repo,out,ds,script,timeout):
    sys.path.insert(0,str(repo));from ete3 import Tree;from kncl import kNCL
    folder=out/'runs'/ds['id'];folder.mkdir(parents=True,exist_ok=True);ts=list(map(parse,ds['trees']))
    print(ds['id'],flush=True)
    for i,j in it.combinations(range(25),2):
        p=folder/f'{i:02d}_{j:02d}.json'
        if p.exists() and read(p).get('status')=='ok':continue
        start=time.perf_counter()
        try: vals=pair(ts[i],ts[j],kNCL,Tree,script,timeout);dump(p,dict(status='ok',i=i,j=j,values=vals,seconds=time.perf_counter()-start))
        except Exception as e:dump(p,dict(status='error',i=i,j=j,error=repr(e)));raise
    print(ds['id']+' complete',flush=True)
def execute(repo,out,m,script,limit,timeout,workers):
    import ete3
    if os.environ.get('PYTHONHASHSEED')!='0':raise ValueError('Set PYTHONHASHSEED=0 before running the benchmark')
    versions={p:importlib.metadata.version(p) for p in ('ete3','numpy','scipy','biopython')}
    env=dict(python=sys.version,platform=platform.platform(),packages=versions,kncl_sha256=sha(repo/'kncl.py'),rfplus_sha256=sha(script),script_sha256=sha(Path(__file__)),metrics_sha256=sha(HERE/'tree_metrics.py'),hash_seed='0')
    ep=out/'environment.json'
    if ep.exists() and read(ep)!=env:raise ValueError('Environment/script hashes changed; use a new output directory')
    if not ep.exists():dump(ep,env)
    datasets=m['datasets'][:limit or None]
    if workers==1:
        for ds in datasets:run_dataset(repo,out,ds,script,timeout)
    else:
        from concurrent.futures import ProcessPoolExecutor,as_completed
        with ProcessPoolExecutor(max_workers=workers) as pool:
            jobs=[pool.submit(run_dataset,repo,out,ds,script,timeout) for ds in datasets]
            for job in as_completed(jobs):job.result()
def signrank(d):
    """Two-sided exact sign enumeration, conditional on nonzero absolute ranks (handles ties)."""
    from scipy.stats import rankdata
    d=np.asarray(d);d=d[np.abs(d)>1e-12];n=len(d)
    if n==0:return 1.
    r=rankdata(np.abs(d));obs=abs(np.dot(np.sign(d),r))
    if n>20:raise ValueError('Exact enumeration limited to 20 replicates')
    return sum(abs(np.dot(s,r))>=obs-1e-10 for s in it.product((-1,1),repeat=n))/(2**n)
def holm(rows):
    prev=0.
    for i,row in enumerate(sorted(rows,key=lambda x:x['p_raw'])):
        prev=max(prev,min(1.,(len(rows)-i)*row['p_raw']));row['p_holm']=prev

def analyze(out,m):
    rows=[];status=[]
    for ds in m['datasets']:
        folder=out/'runs'/ds['id'];mat=np.zeros((5,25,25));ok=0
        for i,j in it.combinations(range(25),2):
            p=folder/f'{i:02d}_{j:02d}.json'
            if p.exists() and (r:=read(p)).get('status')=='ok':mat[:,i,j]=mat[:,j,i]=r['values'];ok+=1
        status.append(dict(dataset=ds['id'],successful_pairs=ok,total_pairs=300))
        if ok!=300:continue
        for method,a in zip(METHODS,mat):
            s,d=scores(a);rows.append(dict(group=ds['group'],rep=ds['rep'],condition=ds['condition'],method=method,silhouette=s,dunn=d))
    write_csv(out/'dataset_status.csv',status);write_csv(out/'replicate_scores.csv',rows)
    if len(rows)!=len(m['datasets'])*5:print('Incomplete experiment: no inferential summaries produced.');return
    rng=np.random.default_rng(seed_for(m['seed'],'bootstrap'));summ=[];tests=[];sens=[]
    def ci(x):
        x=np.array(x);b=x[rng.integers(0,len(x),size=(10000,len(x)))].mean(axis=1);lo,hi=np.quantile(b,[.025,.975]);return dict(mean=float(x.mean()),median=float(np.median(x)),sd=float(x.std(ddof=1)),ci_low=float(lo),ci_high=float(hi))
    lookup={(r['group'],r['condition'],r['method'],r['rep']):r for r in rows};reps=range(1,m['replicates']+1)
    def vec(g,c,method,score):return np.array([lookup[g,c,method,r][score] for r in reps])
    for g in GROUPS:
        family=[]
        for c in CONDITIONS:
            for method in METHODS:
                for score in ('silhouette','dunn'):
                    x=vec(g,c,method,score);summ.append(dict(group=g,condition=c,method=method,score=score,n=len(x),**ci(x)))
                    if c!='reference':sens.append(dict(group=g,condition=c,method=method,score=score,n=len(x),**ci(x-vec(g,'reference',method,score))))
            for baseline in METHODS:
                if baseline=='RF(k-NCL)':continue
                for score in ('silhouette','dunn'):
                    d=vec(g,c,'RF(k-NCL)',score)-vec(g,c,baseline,score)
                    row=dict(group=g,condition=c,baseline=baseline,score=score,n=len(d),wins=int(sum(d>1e-12)),ties=int(sum(abs(d)<=1e-12)),losses=int(sum(d< -1e-12)),**ci(d),p_raw=signrank(d) if c=='reference' else '',p_holm='')
                    tests.append(row)
                    if c=='reference':family.append(row)
        holm(family) # prespecified 8 primary tests per species group; sensitivity comparisons descriptive
    # Descriptive overall averages with a stratified bootstrap (resample replicates within each group).
    def stratified_ci(x):
        x=np.asarray(x); boot=np.stack([v[rng.integers(0,len(v),size=(10000,len(v)))].mean(axis=1) for v in x]).mean(axis=0)
        lo,hi=np.quantile(boot,[.025,.975]);return dict(mean=float(x.mean()),median=float(np.median(x)),sd=float(x.std(ddof=1)),ci_low=float(lo),ci_high=float(hi))
    for c in CONDITIONS:
        for method in METHODS:
            for score in ('silhouette','dunn'):
                x=np.stack([vec(g,c,method,score) for g in GROUPS]);summ.append(dict(group='overall',condition=c,method=method,score=score,n=x.size,**stratified_ci(x)))
                if c!='reference':
                    d=x-np.stack([vec(g,'reference',method,score) for g in GROUPS]);sens.append(dict(group='overall',condition=c,method=method,score=score,n=d.size,**stratified_ci(d)))
    write_csv(out/'summary.csv',summ);write_csv(out/'paired_comparisons.csv',tests);write_csv(out/'perturbation_sensitivity.csv',sens)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--repo',type=Path,default=HERE.parents[1]);p.add_argument('--out',type=Path,default=HERE/'results');p.add_argument('--replicates',type=int,default=10);p.add_argument('--seed',type=int,default=20261129);p.add_argument('--limit',type=int,default=0,help='Number of datasets to run, not pairs');p.add_argument('--plan-only',action='store_true');p.add_argument('--analyze-only',action='store_true');p.add_argument('--rfplus-script',type=Path);p.add_argument('--rfplus-timeout',type=float,default=180);p.add_argument('--workers',type=int,default=1);a=p.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True);mp=out/'manifest.json'
    if a.analyze_only:analyze(out,read(mp));return
    if not 2<=a.replicates<=20 or a.limit<0 or a.workers<1:p.error('Replicates must be 2–20 and limit nonnegative')
    repo=a.repo.resolve()
    if mp.exists():
        m=read(mp)
        if m['seed']!=a.seed or m['replicates']!=a.replicates or any(sha(repo/s['path'])!=s['sha256'] for s in m['sources'].values()):raise ValueError('Existing manifest differs from requested design/source data')
    else:m=plan(repo,a.replicates,a.seed);dump(mp,m)
    write_csv(out/'perturbation_details.csv',m['perturbations']);print(f"{len(m['datasets'])} datasets; {len(m['datasets'])*300} pair comparisons",flush=True)
    if a.plan_only:return
    if not a.rfplus_script or not a.rfplus_script.is_file():p.error('Provide --rfplus-script path to original RF+.py')
    execute(repo,out,m,a.rfplus_script.resolve(),a.limit,a.rfplus_timeout,a.workers);analyze(out,m)
if __name__=='__main__':main()
