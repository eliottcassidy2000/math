"""Attach marked collars to a *supplied* simplicial exterior, or test the product double.
Input maps are from local cap vertex IDs to exterior vertex IDs.
No arbitrary homology-equivalent map is substituted for the marked PL map.
"""
from caps import closure,betti,oriented_manifold_boundary
import json,pathlib,sys
def normalize(facets):
    F=sorted(tuple(sorted(f)) for f in facets)
    assert all(len(f)==len(set(f))==5 for f in F)
    assert len(F)==len(set(F))
    return F
def join(exterior,attachments):
    F=normalize(exterior); old=set(x for f in F for x in f)
    free=max(old)+1; border=set(oriented_manifold_boundary(F));seen=set(); tags=[]
    for doc,mp in attachments:
        BF=doc['outer_boundary_facets']; C=doc['facet_list']
        bverts={v for face in BF for v in face}
        assert set(mp)==bverts and len(set(mp.values()))==len(mp)
        assert set(mp.values())<=old
        assert not(seen&set(mp.values()));seen.update(mp.values())
        fac={tuple(sorted(mp[v] for v in f)) for f in BF}
        assert fac<=border and len(fac)==len(BF)
        border-=fac
        locals=set(x for f in C for x in f)
        mp=dict(mp)
        for v in sorted(locals-bverts):mp[v]=free;free+=1
        F+=normalize([[mp[x] for x in f] for f in C])
        tags.append({"polygon":doc["polygon"],
            **{k:[[e,[mp[x] for x in f]] for e,f in doc['markings'][k]]
                for k in ['core','negative_parallel']}})
    assert not border
    F=normalize(F)
    assert oriented_manifold_boundary(F)==[]
    return F,tags
def tournament_bits(F):
    return [{"pair":f[:2],"triple":f[2:]} for f in F]
if __name__=='__main__':
    doc=json.loads(pathlib.Path(sys.argv[1]).read_text())
    if len(sys.argv)==2:
        B={v for f in doc['outer_boundary_facets'] for v in f}
        F,tags=join(doc['facet_list'],[(doc,dict(zip(B,B)))])
        b=betti(closure(F)); assert b==[1,2,2,2,1],b
        print(json.dumps({"status":"control only: product double T^2 x S^2","facet_count":len(F),"betti_F2":b}))
    else:raise SystemExit("Import join() with the real exterior and explicit marked interface maps.")
