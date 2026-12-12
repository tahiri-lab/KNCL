"""Auxiliary-root sensitivity of the k-NCL implementation."""
import argparse, csv, hashlib, io, json, math, random, statistics, sys, time, traceback, zipfile
from pathlib import Path
from collections import defaultdict
from Bio import Phylo
import numpy as np

HERE=Path(__file__).resolve().parent

def read(s): return Phylo.read(io.StringIO(s),'newick')
def graph(s):
    t=read(s); adj={v:{} for v in t.find_clades()}; labels={v:v.name for v in t.get_terminals()}
    if None in labels.values() or len(set(labels.values()))!=len(labels): raise ValueError('Invalid leaf labels')
    for v in t.find_clades():
        for c in v.clades:
            w=c.branch_length
            if w is None or not math.isfinite(w) or w<0: raise ValueError('Invalid branch length')
            adj[v][c]=adj[c][v]=w
    # Suppress non-leaf degree-two vertices (including the original root).
    for v in list(adj):
        if v not in labels and len(adj[v])==2:
            a,b=list(adj[v]); w=adj[v][a]+adj[v][b]; del adj[a][v]; del adj[b][v]; del adj[v]; adj[a][b]=adj[b][a]=w
    return adj,labels

def reroot(s,leaf):
    a,l=graph(s); v=next(v for v in l if l[v]==leaf); u=next(iter(a[v])); w=a[v][u]; del a[v][u]; del a[u][v]; r=object(); a[r]={v:w/2,u:w/2}; a[v][r]=a[u][r]=w/2
    def emit(v,p):
        if v in l:
            name=l[v]
            if any(c in name for c in "(),:;[]' \t\n"): raise ValueError('Unsupported leaf label: '+name)
            return name,name
        kids=[]
        for c,w in a[v].items():
            if c is p: continue
            mn,nw=emit(c,v); kids.append((mn,nw+':'+format(w,'.17g')))
        kids.sort();return kids[0][0],'('+','.join(x[1] for x in kids)+')'
    return emit(r,None)[1]+';'

def features(s, taxa):
    t=read(s); idx={x:i for i,x in enumerate(taxa)}; n=len(taxa); full=(1<<n)-1; masks={}; depths={t.root:0.}; ids={}; d=np.zeros(n); lca=np.zeros((n,n)); splits=set()
    observed=[x.name for x in t.get_terminals()]
    if len(observed)!=n or set(observed)!=set(taxa): raise ValueError('Leaf set mismatch')
    for v in t.find_clades(order='preorder'):
        for c in v.clades:
            if c.branch_length is None or not math.isfinite(c.branch_length) or c.branch_length<0: raise ValueError('Invalid output length')
            depths[c]=depths[v]+c.branch_length
    for v in t.find_clades(order='postorder'):
        if v.is_terminal():
            i=idx[v.name];masks[v]=1<<i; ids[v]=[i];d[i]=depths[v]
        else:
            m=0; x=[]
            for c in v.clades:
                m|=masks[c]; y=ids[c]
                if x:lca[np.ix_(x,y)]=depths[v];lca[np.ix_(y,x)]=depths[v]
                x.extend(y)
            masks[v]=m;ids[v]=x
        m=masks[v];other=full^m
        if m.bit_count()>1 and other.bit_count()>1:splits.add(min(m,other))
    D=d[:,None]+d[None,:]-2*lca;np.fill_diagonal(D,0)
    return splits,D

def load_manifest(p):
    if p.suffix=='.zip':
        with zipfile.ZipFile(p) as z:
            names=[x for x in z.namelist() if x.endswith('/biological/manifest.json')]
            if len(names)!=1:raise ValueError('Expected one biological manifest in ZIP')
            return json.loads(z.read(names[0]))
    return json.loads(p.read_text())

def plan(m,seed):
    rng=random.Random(seed); groups=defaultdict(list)
    for t in m['tasks']:
        if t['method']=='kncl' and t['k_rule']=='default':groups[t['group'],t['requested_overlap'],t['strategy']].append(t)
    assert len(groups)==24, list(groups)
    pairs=[];tasks=[]
    for cell,ts in sorted(groups.items()):
        candidates=[]
        for t in sorted(ts,key=lambda x:x['pair_id']):
            if all(w>0 for key in ('tree1','tree2') for v,nbs in graph(t[key])[0].items() for w in nbs.values()): candidates.append(t)
        if not candidates:raise ValueError('No strictly positive pair for '+str(cell))
        t=rng.choice(candidates); common=sorted(set(x.name for x in read(t['tree1']).get_terminals())&set(x.name for x in read(t['tree2']).get_terminals())); roots=[common[0]]+rng.sample(common[1:],4)
        pair={key:t[key] for key in ('pair_id','group','strategy','requested_overlap','overlap','n','k','tree1','tree2')};pair['roots']=roots;pair['eligible_pairs_in_cell']=len(candidates); pairs.append(pair)
        for i,root in enumerate(roots):
            run=dict(pair_id=t['pair_id'],id=f'{len(pairs):02d}_{i}',root=root,root_index=i,k=t['k']);
            for key in ('tree1','tree2'):
                orig=t[key]; rr=reroot(orig,root); taxa=sorted(x.name for x in read(orig).get_terminals()); s,d=features(orig,taxa);s2,d2=features(rr,taxa)
                if s!=s2 or not np.allclose(d,d2,rtol=1e-10,atol=1e-9):raise ValueError('Rerooting changed input')
                run[key]=rr
            tasks.append(run)
    return dict(seed=seed,pairs=pairs,tasks=tasks)

def write_json(p,d):
    tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(d,indent=2),encoding='utf8');tmp.replace(p)
def write_csv(p,rows):
    if not rows:return
    with p.open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def analyze(m,out):
    rows=[];pairrows=[];status=[];by=defaultdict(list)
    for t in m['tasks']:
        p=out/'runs'/(t['id']+'.json');r=json.loads(p.read_text()) if p.exists() else {'status':'not_run'}
        status.append(dict(id=t['id'],pair_id=t['pair_id'],root=t['root'],status=r['status']))
        if r['status']=='ok':by[t['pair_id']].append((t,r))
    for p in m['pairs']:
        rr=sorted(by[p['pair_id']],key=lambda x:x[0]['root_index']);base=next((r for t,r in rr if t['root_index']==0),None)
        if base is None:continue
        taxa=sorted(set(x.name for x in read(p['tree1']).get_terminals())|set(x.name for x in read(p['tree2']).get_terminals())); iu=np.triu_indices(len(taxa),1);b=[features(base[f'completed{i}'],taxa) for i in (1,2)]; local=[]
        for t,r in rr:
            if t['root_index']==0:continue
            ds=[]
            for i in (1,2):
                s,d=features(r[f'completed{i}'],taxa);bs,bd=b[i-1]; orig=set(x.name for x in read(p[f'tree{i}']).get_terminals()); flag=np.array([x not in orig for x in taxa]); use=flag[iu[0]]|flag[iu[1]];diff=(d-bd)[iu][use]; denom=float(bd[iu][use].mean());rf=len(s^bs);nr=rf/(len(s)+len(bs)) if s or bs else 0.;err=float(np.sqrt(np.mean(diff**2))/denom)
                ds.append(dict(direction=i,rf=rf,nrf=nr,path_nrmse=err,topology_changed=int(rf>0),path_changed=int(np.max(np.abs(diff))>1e-8*max(1.,float(bd.max())))))
            common=dict(pair_id=p['pair_id'],group=p['group'],strategy=p['strategy'],requested_overlap=p['requested_overlap'],root=t['root'],default_root=p['roots'][0]);rows.extend(dict(**common,**x) for x in ds)
            local.append(dict(**common,nrf=statistics.mean(x['nrf'] for x in ds),path_nrmse=statistics.mean(x['path_nrmse'] for x in ds),either_topology_changed=int(any(x['topology_changed'] for x in ds)),either_path_changed=int(any(x['path_changed'] for x in ds))))
        pairrows.extend(local)
    write_csv(out/'task_status.csv',status);write_csv(out/'direction_sensitivity.csv',rows);write_csv(out/'root_comparisons.csv',pairrows)
    summaries=[]
    def summary(label,rs):
        if not rs:return
        summaries.append(dict(condition=label,comparisons=len(rs),pairs=len(set(x['pair_id'] for x in rs)),topology_changed=sum(x['either_topology_changed'] for x in rs),path_changed=sum(x['either_path_changed'] for x in rs),pairs_with_topology_change=len({x['pair_id'] for x in rs if x['either_topology_changed']}),pairs_with_path_change=len({x['pair_id'] for x in rs if x['either_path_changed']}),median_nrf=statistics.median(x['nrf'] for x in rs),max_nrf=max(x['nrf'] for x in rs),median_path_nrmse=statistics.median(x['path_nrmse'] for x in rs),max_path_nrmse=max(x['path_nrmse'] for x in rs)))
    summary('all',pairrows)
    for overlap in (.2,.5,.8):summary(str(overlap),[x for x in pairrows if x['requested_overlap']==overlap])
    for strategy in ('random','clustered'):summary(strategy,[x for x in pairrows if x['strategy']==strategy])
    write_csv(out/'summary.csv',summaries); print('Statuses:',{s:sum(x['status']==s for x in status) for s in set(x['status'] for x in status)});print('Summary:',summaries)

def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--manifest',type=Path,required=True);a.add_argument('--repo',type=Path,default=HERE.parent.parent);a.add_argument('--out',type=Path,default=HERE/'results');a.add_argument('--limit',type=int,default=0);a.add_argument('--plan-only',action='store_true');a.add_argument('--analyze-only',action='store_true');a.add_argument('--retry-failed',action='store_true');args=a.parse_args();out=args.out;out.mkdir(parents=True,exist_ok=True);(out/'runs').mkdir(exist_ok=True)
    m=plan(load_manifest(args.manifest),20261128);mp=out/'manifest.json'
    if mp.exists() and json.loads(mp.read_text())!=m:raise ValueError('Existing manifest differs; use a new output directory')
    write_json(mp,m);print('Planned',len(m['pairs']),'pairs and',len(m['tasks']),'runs')
    if args.plan_only:return
    if not args.analyze_only:
        sys.path.insert(0,str(args.repo.resolve()));from ete3 import Tree;import ete3;import kncl
        env=dict(python=sys.version,ete3=ete3.__version__,kncl_sha256=hashlib.sha256(Path(kncl.__file__).read_bytes()).hexdigest(),script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
        ep=out/'environment.json'
        if ep.exists() and json.loads(ep.read_text())!=env:raise ValueError('Environment differs from existing runs; use a new output directory')
        write_json(ep,env)
        for t in m['tasks'][:args.limit or None]:
            dest=out/'runs'/(t['id']+'.json')
            if dest.exists() and (not args.retry_failed or json.loads(dest.read_text())['status']=='ok'):continue
            r=dict(id=t['id'],status='error');start=time.perf_counter()
            try:
                x,y=Tree(t['tree1'],format=1),Tree(t['tree2'],format=1);start=time.perf_counter();c1,c2=kncl.kNCL(x,y,k=t['k']);r['runtime_s']=time.perf_counter()-start;r.update(completed1=c1.write(format=1,dist_formatter='%.17g'),completed2=c2.write(format=1,dist_formatter='%.17g'))
                union=sorted(set(x.get_leaf_names())|set(y.get_leaf_names()))
                for i in (1,2):
                    orig=sorted(v.name for v in read(t[f'tree{i}']).get_terminals());s,d=features(t[f'tree{i}'],orig);_,D=features(r[f'completed{i}'],union);ids=[union.index(v) for v in orig]
                    if not np.allclose(d,D[np.ix_(ids,ids)],rtol=1e-7,atol=1e-8):raise ValueError('Input distances not preserved')
                    cs,_=features(r[f'completed{i}'],union); reduced=set(); full=(1<<len(orig))-1
                    for split in cs:
                        mask=sum(1<<j for j,u in enumerate(ids) if split&(1<<u)); other=full^mask
                        if mask.bit_count()>1 and other.bit_count()>1:reduced.add(min(mask,other))
                    if reduced!=s:raise ValueError('Input unrooted topology not preserved')
                r['status']='ok'
            except Exception:r['error']=traceback.format_exc()
            write_json(dest,r);print(t['id'],t['root'],r['status'],flush=True)
    analyze(m,out)
if __name__=='__main__':main()
