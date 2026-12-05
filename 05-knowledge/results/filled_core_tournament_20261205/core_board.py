"""Sparse complete marked tournament for the filled core; no dense N^2 matrix."""
import json,sys,itertools,hashlib
from collections import Counter
d=json.load(open(sys.argv[1]));F=set(map(tuple,d['facets']))
assert len(F)==len(d['facets'])
A=sorted({f[:2] for f in F});B=sorted({f[2:] for f in F})
ai={a:i for i,a in enumerate(A)};bi={b:i for i,b in enumerate(B)}
arcs=sorted((ai[f[:2]],bi[f[2:]]) for f in F)
decode={A[a]+B[b] for a,b in arcs}
assert decode==F and all(len(f)==5 and tuple(sorted(f))==f for f in decode)
def read(a,b):
 # Cross-bank arcs point B-to-A by default; membership selects the reverse.
 return A[a]+B[b] in F
for a,b in arcs:assert read(a,b)
surface=Counter(x for t in d['literal_filling_meridian_disk'] for x in itertools.combinations(t,2))
walk=d['disk_boundary_walk_of_winding_3_1']
assert set(surface.values())=={1,2}
assert {e for e,n in surface.items() if n==1}=={tuple(sorted((a,b))) for a,b in zip(walk,walk[1:]+walk[:1])}
P={tuple(t) for t in d['pre_glue_source_face_data']['matched_3d_attaching_faces']}
counts=Counter(t for f in F for t in itertools.combinations(f,4) if t in P)
assert len(counts)==5700 and set(counts.values())=={2}
report={'pair_bank':len(A),'triple_bank':len(B),'nondefault_cross_arcs':len(arcs),'sealed_port_tetrahedra':len(P),
'meridian_disk_triangles':len(d['literal_filling_meridian_disk']),'meridian_walk_edges':len(walk),
'facet_digest':hashlib.sha256(json.dumps(sorted(decode),separators=(',',':')).encode()).hexdigest()}
json.dump({'pair_bank':A,'triple_bank':B,'cross_A_to_B':arcs,'marks':{'sealed_port':sorted(P),
'meridian_disk':d['literal_filling_meridian_disk'],'meridian_walk':walk},'report':report},open(sys.argv[2],'w'),separators=(',',':'))
print(json.dumps(report,indent=2))
