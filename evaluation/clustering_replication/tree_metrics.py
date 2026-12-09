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

