# Full-degree credits for the selective shadow, in one signed closure

Fix a maximum-degree center v, S=N(v), and its r isolated link sites I. Retain J⊆I, j=|J|, in every swap. Work with the exterior U₀ outside N[v], of size u₀, and discard a set Z⊆U₀ containing the entire exterior shadow of J. Outsiders may be discarded voluntarily as well. Put M=d−j, ε=(d−r) mod 2, Q₀=d(d−2)+r−ε, Q(J)=Q₀−(d−1)j. Let L=e(S,U₀) and c_z=|N(z)∩S|, using full rather than capped contacts.

The two quantities that must be kept separate are
```
L' = L − Σ_(z∈Z)c_z,                u=u₀−|Z|,
h_actual = 2u−L',
P = 3(2u−Q(J))+2(Q(J)−L')
  = 6u₀−2L−Q(J)+2Σ_(z∈Z)(c_z−3).
```
The first equality for L' is exact: a retained isolate has no contacts to undiscarded outsiders, so subtracting its nominal capacity and its actual deficit separately cannot change L'. Voluntarily dropping an outsider with three contacts improves h_actual by one while leaving P unchanged. Four contacts improve P by two. The value h_actual is not interchangeable with the scalar certificate floor(P/3).

## Signed closure, without a cap at three

The [contact-credit theorem](https://github.com/eliottcassidy2000/math/commit/8a1f83d6225be3ac79bbbb68b1d2ec98643c3310) gives a safe (d+1)-set if floor(P/3)≥1 and floor(P/3)+j≥6; the proof applies for any superset of the retained shadow because the excluded outsiders need not be used in a swap. If r≤5, it suffices to maximize
```
P+3j = 6u₀−2L−Q₀ + (d+2)|J| + 2Σ_(z∈Z)(c_z−3).
```
The bound is reached when this integer is at least 18. Make a maximum-weight closure network on the isolates and all exterior sites. An isolate has weight d+2; an outsider z has weight 2(c_z−3), positive or negative as appropriate. The only protection arcs are isolate → each outsider within its shadow; give those capacities more than the sum of the absolute finite weights. As usual a positive weight gives a source arc, a negative weight gives a sink arc. Thus one ordinary nonnegative min-cut optimizes the *full signed credit*. In particular every outsider of degree above three can be added to Z for its positive credit even if no isolate forces it. Outsiders with exactly three contacts can be included on ties. This differs from capping the credit and restricting Z to the compulsory shadow. If r>5, one can still evaluate the two threshold conditions on each J, but the unconstrained cut maximizer of P+3j need not certify both.

## Exact fixed-selection ledger and a stronger nonsimple budget

For fixed J write a_a=|N(a)∩(U₀−Z)| for the actual remaining exterior degree at each active parent a in S−J. Let S_x be the sum of the x largest of these degrees, rather than the nominal worst-case x(d−2)+min(x,r−j). In the all-contact support count, failure requires at least w≥2u−L' simple mates. With x=M−w, the number of exact-two outsiders touching nonsimple parents is at most min(S_x, floor((S_x+wx)/2)), because a mixed support cannot repeat at a simple parent. Thus the exact certificate uses
```
F ≥ 3u−L'−2w − min(S_x, floor((S_x+wx)/2))
```
against a valid triangle-free K₂,₃-free support ceiling for every integer w in [max(0,2u−L'), min(M,u)]. This retains whether contacts actually survive at individual active parents. The link-based all-contact swaps are as in the [selective-shadow lemma](https://github.com/eliottcassidy2000/math/commit/e678e9a89f1e6951f186996566d2c8e3b1e0bcf0).

For any fixed J, including all outsiders with c_z≥3 in Z can only strengthen this exact certificate: the quantity 3u−L' does not decrease, the lower limit on w increases, the upper limit does not increase, and each actual parent capacity only decreases. This dominance argument does not exclude a further advantage from particular low-contact deletions; they are merely nonbeneficial for the scalar closure score if not mandatory.

The [original closure cut](https://github.com/eliottcassidy2000/math/commit/e678e9a89f1e6951f186996566d2c8e3b1e0bcf0) controls unions of shadows, the [actual mixed contacts ledger](https://github.com/eliottcassidy2000/math/commit/29c0768aeedf43bc53cc43414b6611031b07353e) separates which parent pays a slot, and the [order-43 triangle debit](https://github.com/eliottcassidy2000/math/commit/3b62ab1508ec736d287f61ce943ecac240142723) shows how the remaining support chart can carry additional constraints beyond its size. No failure of a cut is an obstruction to a safe set in the host, and unrestricted Erdős #151 remains open.
