"""Reference-based measures, with rooted clades and full precision path distances."""
import io, math
import numpy as np
from Bio import Phylo

def parse(s):
    return Phylo.read(io.StringIO(s), 'newick')

def names(t):
    x=[v.name for v in t.get_terminals()]
    if None in x or len(x)!=len(set(x)): raise ValueError('Missing or duplicate leaf names')
    return set(x)

def masks(t,idx):
    out={}
    for v in t.find_clades(order='postorder'):
        out[v]=(1<<idx[v.name]) if v.is_terminal() else 0
        for c in v.clades: out[v] |= out[c]
    return set(out.values())

def clades(ms,keep):
    return {x for m in ms if (x:=m&keep)!=keep and x.bit_count()>1}

def distances(t,idx,unit=False):
    n=len(idx); depth={t.root:0.}; ids={}; lca=np.zeros((n,n)); d=np.zeros(n)
    for v in t.find_clades(order='preorder'):
        for c in v.clades:
            if not unit and (c.branch_length is None or not math.isfinite(c.branch_length)):
                raise ValueError('Missing/nonfinite branch length')
            depth[c]=depth[v]+(1. if unit else c.branch_length)
    for v in t.find_clades(order='postorder'):
        if v.is_terminal():
            i=idx[v.name];ids[v]=[i];d[i]=depth[v]
        else:
            a=[]
            for c in v.clades:
                b=ids[c]
                if a: lca[np.ix_(a,b)]=depth[v];lca[np.ix_(b,a)]=depth[v]
                a.extend(b)
            ids[v]=a
    D=d[:,None]+d[None,:]-2*lca;np.fill_diagonal(D,0.)
    return D

def evaluate(task,result,weighted=True):
    ref=parse(task['reference']); taxa=sorted(names(ref));idx={x:i for i,x in enumerate(taxa)}
    n=len(taxa);full=(1<<n)-1;rm=masks(ref,idx);rc=clades(rm,full)
    iu=np.triu_indices(n,1);rd=distances(ref,idx) if weighted else None
    rows=[]; cds=[]; ccs=[]
    for direction in (1,2):
        orig=parse(task[f'tree{direction}']);comp=parse(result[f'completed{direction}']);original=names(orig)
        if names(comp)!=set(taxa): raise ValueError('Completed leaf set does not equal reference union')
        keep=sum(1<<idx[x] for x in original);missing=sorted(set(taxa)-original)
        if not missing:raise ValueError('No missing taxa in completion direction')
        cm=masks(comp,idx);cc=clades(cm,full);oc=clades(masks(orig,idx),keep);rsub=clades(rm,keep)
        if oc!=rsub:raise ValueError('Input topology does not match restricted reference')
        if clades(cm,keep)!=oc:raise ValueError('Original rooted topology not preserved')
        exact=sum(clades(rm,keep|(1<<idx[x]))==clades(cm,keep|(1<<idx[x])) for x in missing)
        row=dict(direction=direction,n_missing=len(missing),exact=exact,placement=exact/len(missing),rf=len(cc^rc),nrf=len(cc^rc)/(len(cc)+len(rc)))
        ccs.append(cc)
        if weighted:
            cd=distances(comp,idx);od=distances(orig,idx);ids=[idx[x] for x in sorted(original)]
            max_change=float(np.max(np.abs(cd[np.ix_(ids,ids)]-od[np.ix_(ids,ids)])))
            max_input=float(np.max(np.abs(od[np.ix_(ids,ids)]-rd[np.ix_(ids,ids)])))
            tol=1e-7*max(1.,float(rd.max()))
            if max_change>tol or max_input>tol:raise ValueError(f'Original path lengths not preserved: {max_change}, {max_input}, tol={tol}')
            err=(cd-rd)[iu]; flag=np.array([x not in original for x in taxa]);use=flag[iu[0]]|flag[iu[1]]
            row.update(bsd=float(np.linalg.norm(err)),nrmse=float(np.sqrt(np.mean(err**2))/rd[iu].mean()),missing_nrmse=float(np.sqrt(np.mean(err[use]**2))/rd[iu][use].mean()),max_preservation_error=max_change,max_input_reference_error=max_input)
            cds.append(cd)
        rows.append(row)
    keys=['placement','rf','nrf']+(['bsd','nrmse','missing_nrmse'] if weighted else [])
    pair={k:float(np.mean([r[k] for r in rows])) for k in keys}
    pair.update(exact=sum(r['exact'] for r in rows),n_missing=sum(r['n_missing'] for r in rows),mutual_rf=len(ccs[0]^ccs[1]))
    if weighted:pair['mutual_bsd']=float(np.linalg.norm((cds[0]-cds[1])[iu]))
    return pair,rows
