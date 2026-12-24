"""Sequence-only alignment and symmetric quartet distances on identical residue columns."""
from itertools import combinations
import numpy as np
import parasail
from scipy.spatial import cKDTree
from seagate_project import require

METRICS = ("aa","geometry","contact","three_di")
CANONICAL = np.zeros(256,bool)
CANONICAL[list(b"ACDEFGHIKLMNPQRSTVWY")] = True


def pair_map(a,b,opening):
    result = parasail.nw_trace_striped_16(a,b,opening,1,parasail.blosum62)
    if result.saturated:
        result = parasail.nw_trace_striped_32(a,b,opening,1,parasail.blosum62)
    tr = result.traceback
    require(not result.saturated and tr.query.replace("-","")==a and tr.ref.replace("-","")==b,
            "Alignment traceback")
    left = np.frombuffer(tr.query.encode(),"u1") != 45
    right = np.frombuffer(tr.ref.encode(),"u1") != 45
    return np.where(right,np.cumsum(right)-1,-1)[left]


def common_sites(sequences,opening=11):
    # A column must be present and consistent in every pairwise alignment.
    maps = {(i,j):pair_map(sequences[i],sequences[j],opening)
            for i,j in combinations(range(len(sequences)),2)}
    idx = np.stack([np.arange(len(sequences[0]))]+[maps[0,j] for j in range(1,len(sequences))])
    idx = idx[:,(idx>=0).all(axis=0)]
    for (i,j),m in maps.items():
        if i:
            idx = idx[:,m[idx[i]]==idx[j]]
    return idx


def contrast(values):
    # AB|CD, pairs in combinations order AB, AC, AD, BC, BD, CD.
    ab,ac,ad,bc,bd,cd = values
    return (ac+ad+bc+bd)/4 - (ab+cd)/2


def distances(aa,xyz,ss,indices):
    """Local distance disagreement on the union of neighborhoods and 8 Å contact changes."""
    n,k = aa.shape
    nearby = [cKDTree(x).query_pairs(15.,output_type="ndarray") for x in xyz]
    codes = np.unique(np.concatenate([a[:,0]*k+a[:,1] for a in nearby]))
    left,right = np.divmod(codes,k)
    keep = ((indices[:,right]-indices[:,left])>=3).all(axis=0)
    left,right = left[keep],right[keep]
    d = np.linalg.norm(xyz[:,left]-xyz[:,right],axis=2)
    contacts = d<=8
    possible = contacts.any(axis=0)
    valid = ((ss>=65)&(ss<=90)&(ss!=88)&(indices>0)).all(axis=0)
    dis = []
    for i,j in combinations(range(n),2):
        diff = np.abs(d[i]-d[j])
        geo = sum(np.count_nonzero(diff>t) for t in (.5,1.,2.,4.))/(4*len(diff)) if len(diff) else np.nan
        con = np.mean(contacts[i,possible]!=contacts[j,possible]) if possible.any() else np.nan
        tri = np.mean(ss[i,valid]!=ss[j,valid]) if valid.any() else np.nan
        dis.append([np.mean(aa[i]!=aa[j]),geo,con,tri])
    return np.array(dis),len(left),int(possible.sum()),int(valid.sum())


def measure(arrays,ss,opening=11,cut=70):
    seq = [a["aa"].tobytes().decode() for a in arrays]
    idx = common_sites(seq,opening)
    mask = np.stack([CANONICAL[a["aa"][ix]] & (a["p"][ix]>=cut) for a,ix in zip(arrays,idx)]).all(axis=0)
    info = dict(aligned=idx.shape[1],sites=int(mask.sum()),coverage=float(mask.sum()/max(map(len,seq))))
    if mask.sum()<30:
        return dict(info,status="under_30_sites"),None
    idx = idx[:,mask]
    sub = np.stack([a[ix] for a,ix in zip(arrays,idx)])
    tri = np.stack([np.where(ix<len(t)-1,t[ix],0) for t,ix in zip(ss,idx)])
    pairs,near,contacts,n3 = distances(sub["aa"],sub["xyz"],tri,idx)
    info.update(neighbors=near,contacts=contacts,three_di_sites=n3,min_plddt=float(sub["p"].mean(1).min()))
    if len(arrays)==4:
        info.update(zip(METRICS,contrast(pairs)))
    else:
        info.update(zip(METRICS,pairs[0]))
    return dict(info,status="ok" if near>=30 else "under_30_neighbors"),pairs
