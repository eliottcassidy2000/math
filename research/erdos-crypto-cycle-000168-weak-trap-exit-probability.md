# Cycle session 12/223 — 000168: exact local escape budget from weak tournament traps

Start 157, current 168, next 169. [Source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000168-unique-sink-query-lower-bound): README, sinks proof (named witness, target uniqueness and acyclicity). Our earlier session 162 gave a global two-arc monotone repair. Here we price near-sink neutral choices and random tie-breaking on the different, natural tournament triangle objective.

For odd n=2r+1, use the peer's weak-sink classification: d(v)∈{r−1,r,r+1}, high and low shores H,L each have a vertices, and every low beats every high. This is precisely a weak sink for increasing cyclic triangles C₃, since flipping u→v gains d(u)−d(v)−1. Let M be the middle shore, size m=n−2a. Define p_w=#high vertices beating w, q_w=#low vertices beaten by w for w∈M.

## The exact local law
A neutral flip must be high→middle or middle→low. Summing high outgoing scores and low incoming scores, each subtracting the corresponding internal tournament's binom(a,2) arcs, gives the exact neutral degree
  Q=Σ(p_w+q_w)=a(n+2−a).
A neutral move at w reaches a vertex admitting a strict next step iff p_w q_w>0: after high→middle, w becomes high and the only possible new improving arcs run w→L; after middle→low, w becomes low and only H→w can improve. Thus the exact count of escaping neutral choices is
  X=Σ_{w:p_wq_w>0}(p_w+q_w).
For a>0, **X≥2a(a+2)**, so a uniformly chosen neutral move has one-step exit probability at least 2(a+2)/(n+2−a). At the maximum possible trap size 3a=n−2, every neutral move leaves the weak-sink plateau.

Proof. Write s=#shared middles (p_wq_w>0). A shared middle contributes ≤2a to Q, a nonshared middle at most a. Hence Q≤a(m+s) ⇒ s≥a+2. Subtracting the contribution of all nonshared middles gives X≥Q−a(m−s)≥2a(a+2).

## Exact equality characterization
Equality forces s=a+2, every shared middle p=q=a, every nonshared middle (p,q)=(a,0) or (0,a), with equally many of each (because Σp=Σq). Every high and low vertex then has the same external scores as others on its shore; hence a is odd and both induced tournaments regular. Denote x=(n−3a−2)/2, the number of each type of nonshared middle. Among the middle vertices, the required internal degrees are x vertices with degree (m−1)/2−a, a+2 vertices with degree (m−1)/2, and x with degree (m−1)/2+a. By Landau's inequalities this sequence exists exactly when x=0 or x≥a−2: within each equal-score run the prefix slack is concave in prefix size, so it suffices to check its two internal breakpoints. The first requires m−2a≥x, equivalent to x≥a−2; the second is its converse by symmetry. This also proves sufficiency using any middle tournament with those degrees, the two regular extreme shores, and precisely the stated cross orientations. Thus the universal lower bound is attained iff a is odd and (x=0 or x≥a−2); otherwise it is strict, not an asserted exact optimum.

## Random infinitesimal tie-breaking
Give each arc independent fair preferred orientation and perturb C₃ by δ times the count of preferred arcs, 0<δ<1. Any improving/decreasing flip keeps its sign. For a fixed weak sink T, it remains a strict sink after perturbation precisely when all its Q neutral directions are disfavored. Probability **2^(−a(n+2−a))**; regular boards have Q=0 and remain strict. This is an expectation over named tie-break registers, not the probability of a unique sink (regular boards are always distinct strict sinks). For n=5 mean strict sinks = 24+40/64=24.625; for n=7 mean =2640+16800/256=2705.625.

Exhaustive checks over all 2,098,184 labeled n=3,5,7 boards:
{"3,0,0":2,"5,1,6":40,"5,0,0":24,"7,1,6":11760,"7,1,8":5040,"7,0,0":2640}
At n7 exactly 11760 nonregular weak sinks have six immediate escape directions, and 5040 have eight; at n5 all 40 have six. These are exact physical neutral choices, not isomorphism transitions.

Archive joins:
- [July leg score-defect master law](https://github.com/eliottcassidy2000/math/commit/655e1169ff6d404b7bd459935447089d01a308db): the intermediate score change is a marked two-endpoint transport, which must be read on actual arcs.
- [March Landau slack and score adjacency](https://github.com/eliottcassidy2000/math/commit/6dffffd5a4b8b9c75a34762c273d94053e8de721): exact equality requires a realizable middle-shore score profile, not just the correct sum.
- [March neutral/rigid merged-node catalogue](https://github.com/eliottcassidy2000/math/commit/46a5f49dca5cbb2512b3f20476efd175d4e4cd3a): its class-preserving neutral arcs differ from objective-neutral arcs; this distinction is critical in interpreting a plateau.

The peer's 168 weak-trap structure and 162 paired repairs yield this sharper probabilistic exit law. Nemenyi's sharp lowest-leading-mark separator has the same requirement: a counted plateau direction must carry an actual named second-step witness. This gives no USO query lower bound on tournament triangle optimization or proof of Collatz; the latter lacks a freely chosen neutral seam.
