# A six-cell reduction of bare Rule 30 rigidity to a single tail classification

Use the one-vertex delayed tournament, with vertex i<j pointing to j exactly when B_(j−1)(i)=1. The dyadic orbit closure B_α is that of the right register F(x)_i=x_i XOR (x_(i−1) OR x_(i−2)), with missing negative addresses zero. [Euclid proves](https://github.com/eliottcassidy2000/math/blob/edef68b518f7327a138c38027ed6e570b357c227/05-knowledge/results/euclid_rule30_bare_tower_automatic_dyadic_continuity_20261211.md) that any bare-tower automorphism f induces a faithful dyadic homeomorphism g, with S_(g(α))=f(S_α) for the support sets.

**Reduction.** If g sends each nonnegative integer time to a nonnegative integer time, f is the identity. In particular the tower is rigid if the only orbit-closure state that is eventually all ones is B_(-1), the all-ones tape. The latter tail classification remains open. This concerns automorphisms, not non-surjective embeddings.

## A positive-time phase cannot skip two birth pairs

The first three vertices are fixed by [the module and source certificate](https://github.com/eliottcassidy2000/math/blob/160c27a8b304399a4ae5d58ac9efdb6ef063dd24). Suppose [0,2n] is fixed pointwise, n≥1. Every ordinary phase t≤n is fixed by the boundary action, since S_t is contained in the fixed prefix and the phase parametrization is injective.

At time n+1 exactly two occupied addresses lie outside that prefix: the last two, 2n+1 and 2n+2. Therefore the same is true of phase t'=g(n+1), since f preserves the fixed prefix and support incidence. Under the hypothesis t' is ordinary and t'≥n+1. The six-bit physical left rim evolves by
```
 x ← ((x<<2) XOR ((x<<1) OR x)) mod 64.
```
Starting at 1 its orbit is 1,7,19,59,19,59,… . In particular the last six right-register addresses of every physical row t≥2 contain at least three occupied sites; the last two are always occupied for t≥1. If t'≥n+3 all six of these addresses lie strictly beyond 2n. Thus t' is n+1 or n+2. Vertex 1 is fixed and B_t(1)=t mod 2, so g preserves the parity of this time and t'=n+1. The two new addresses are then a fixed set, and their directed arc fixes them one by one. Induction proves the reduction. No uniform richness assumption on late positive-time patterns is needed.

## Exactly what an exceptional finitely supported phase would imply

Every nonzero finite state has top occupied index increasing by exactly 2 under F. Hence no negative integer seed time has finite support: iterating forward would contradict the width of B_0. Inverting a finite state x, write y=F^(-1)x. Beyond the last occupied address of x the recurrence is y_i=y_(i−1) OR y_(i−2), so its tail is either all zero or eventually all one. If y is finite, its top index is 2 less. Going backward among finitely supported states must therefore stop after finitely many steps, at a primitive root whose immediate predecessor is eventually one. Conversely every eventually-one phase maps forward to a finitely supported state, since a triple of ones maps to zero. The all-ones phase is B_(-1) by direct substitution.

Thus the finitely supported phases are a disjoint union of rays α+Z_(≥0) with primitive roots α, each root coming from exactly one eventually-one phase. Distinct roots cannot differ by an ordinary integer: the later one would then have a finite predecessor on the same ray. The usual ray starts at 0. Any other ray contains only noninteger phases, is dense in Z₂ (positive integer translates enter every residue class), and has linearly growing highest occupied index. In particular **one exceptional finitely supported phase would force a dense set of exceptions**, not isolated mistakes in a finite-width cutoff. This does not show that any exceptional phase exists.

Combining the two parts, a nonidentity automorphism would force an exceptional ray. More narrowly, at the first failed induction step it would map an ordinary row to an exceptional finite tape with the same fixed prefix and exactly two occupied sites outside it. This is the only exceptional profile needed to continue the rigidity argument.
