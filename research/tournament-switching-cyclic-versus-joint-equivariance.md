# Tournament switching: every cyclic symmetry lifts, but six vertices fail jointly

In the [triangle readout](./projective-plane-tournament-triangle-one-error-bank.md), take binary edge-flip masks on K_n relative to a named orientation. Let E be their F₂-space and C the subspace of cuts. The switching quotient is E/C, equivalently the full set of triangle parities. Relabelings here permute the coordinates of the **masks**, with reference carried along. This is not the affine relabeling action on actual tournament orientations with a fixed reference.

**Results.** The projection has an equivariant section of sets for every cyclic permutation group, on any number of vertices. For the full symmetric group, a linear section exists for odd n but not for even n≥4. A nonlinear section exists at four vertices but fails at six, the first possible joint failure. At six, exactly two of the sixteen quotient orbits fail to have a simultaneous stabilizer-fixed representative. Their sizes are 12 and 180, so precisely 3/16 of the labeled switching states are obstructed. The 12-state orbit is the five-flag projective-plane orbit.

This is a different carrier from the [regular-factor all-ones seam](https://github.com/eliottcassidy2000/math/blob/f7e81e8b7491d4475db6260ea593e9cf1943ec22/research/project-zeros-equivariant-set-section-all-prime-powers.md). There the fiber line itself is fixed by all relabelings; here the cut space has a nontrivial relabeling action, and simultaneous repair is harder than checking any single permutation.

## Every permutation lifts a fixed class

Use δ for the cut map on vertex labels. Suppose gx+x=δs for an edge mask x, a vertex labeling s, and a permutation g. On every edge orbit of g the sum of gx+x vanishes. For an even vertex cycle, its antipodal edges form an orbit covering each vertex exactly once, so s has zero sum on that cycle. Between two odd vertex cycles, an edge orbit covers every vertex of each cycle an odd number of times, so the two s-sums agree. Add a constant to s if needed to make the common odd-cycle sum zero without affecting the even cycles or δs. Therefore solve (g+1)t=s on the vertex cycles and replace x by x+δt. This lift is fixed by g.

An equivariant section of a finite group map exists iff each target stabilizer fixes some point of the corresponding fiber: choose one fixed lift per orbit and translate. All cyclic stabilizers have one generator, so the argument proves the cyclic claim.

## Linear parity and the first joint failure

For odd n, each mask has an even total of its vertex degree parities. Switching by the set of odd-degree vertices makes all degrees even. This gives a unique even-degree representative in each class, linearly and equivariantly: on even-total vertex labels the degree of δs in characteristic two is n times s. At n=2 the quotient is trivial.

If a linear S_n-section existed at even n≥4, its complement would define an equivariant projection E→C. The stabilizer of a chosen edge forces its image to be either zero or the cut of its two endpoints. Indeed the generating transpositions of the stabilizer have fixed vertices, so cannot exchange the two shores of a cut, and the stabilizer has just those two vertex blocks. By equivariance the same choice holds for every edge. In either case a singleton cut maps to zero: summing the endpoint labels of all incident edges gives the all-ones vertex vector at even n. This cannot be a projection onto C.

At four vertices a triangle-parity word has even weight. Give its zero and all-one words the empty and complete masks; a weight-two word is read by the single edge shared by its two active triangles. This is an equivariant nonlinear section.

At six, the projective-plane face indicator is a nonconstant triangle word by the [two-shore readout proof](./projective-plane-tournament-triangle-balanced-and-symmetric-distances.md). Its stabilizer is transitive on edges: it is transitive on vertices, and the stabilizer of a point acts transitively around its pentagonal link (the link determines every face). Thus any edge mask fixed by the full stabilizer is either empty or complete. Neither realizes the face indicator. Each single permutation still admits a fixed lift, by the first proof.

## Exact six-vertex census

The graph orbit of any lift maps onto its quotient orbit. The lift is fixed by the quotient stabilizer exactly when the orbit sizes agree, by the orbit-stabilizer formula. Use the six-vertex adjacent transpositions to enumerate both orbit partitions. Canonicalize a class by zeroing all five edges through vertex 0. Each fiber has 32 masks. The two obstructed orbit sizes (12,180) have smallest graph lift orbit sizes 72 and 360 respectively.

```python
from itertools import combinations
E = list(combinations(range(6),2))
P = [[E.index(tuple(sorted(t+1 if v==t else t if v==t+1 else v
                          for v in e))) for e in E] for t in range(5)]
cuts = [sum(1<<i for i,(u,v) in enumerate(E) if ((s<<1)>>u ^ (s<<1)>>v)&1)
        for s in range(32)]
def move(x,t):
    return sum(1<<j for i,j in enumerate(P[t]) if x>>i&1)
def can(x):
    return (x^cuts[x&31])>>5
def orbits(n, step):
    label = [-1]*n
    parts = []
    for x in range(n):
        if label[x] >= 0: continue
        q = [x]
        label[x] = len(parts)
        for u in q:
            for t in range(5):
                v = step(u,t)
                if label[v] < 0:
                    label[v] = len(parts)
                    q.append(v)
        parts.append(q)
    return label, parts
G, g = orbits(1<<15,move)
Q, q = orbits(1<<10, lambda x,t: can(move(x<<5,t)))
bad = []
for a in q:
    m = min(len(g[G[(a[0]<<5)^c]]) for c in cuts)
    if m != len(a): bad.append((len(a),m))
assert len(g)==156 and len(q)==16
assert sorted(bad)==[(12,72),(180,360)]
```
