# Square-sum forests with prescribed ranks and residue marks

Start from [the atlas's induced square-forest compiler](https://github.com/eliottcassidy2000/abstract-structures/commit/921dc966de759d03bc915ee34d94401b588f2715), which reserves one interval per rank. The [endpoint card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md) warns that a selected square contact is not a global gluing rule. The [seam-clock card](https://github.com/eliottcassidy2000/abstract-structures/blob/44f8501a28cc253556d68e4a08432ad2fd4b5a42/matrix-tournament/multiple-frobenius-clock-compatibility.md) suggests retaining residue marks rather than rebuilding them after a change of labels. Here the extra marks can be prescribed without losing inducedness, because the underlying carrier is a forest.

## Exact lifting theorem

Let F be a forest on n named vertices, with any prescribed total order of its vertices. Fix an integer modulus m≥1, residues r_v modulo m for the vertex labels, and for every edge uv a residue s_uv modulo m for the **positive** square root of the sum. The only congruence condition is
[
s_{uv}^2 ≡ r_u+r_v \pmod m
]
on every edge. For every ε>0 there are strictly positive distinct integer labels L_v in the specified order, realizing the given residues, such that L_u+L_v is a square if and only if uv is an edge. On edges those square roots have the specified residues and can also all be chosen distinct. The maximum label is
[
O_\varepsilon\bigl((n^2m)^{2+\varepsilon}\bigr).
]
In particular, without residue marks this sharpens the atlas's O(n⁸) cap to n^(4+o(1)). The theorem gives no such sufficiency for a carrier with cycles, and does not produce graceful ranks for an arbitrary tree.

## Proof

Necessity is immediate. For sufficiency root each component and assign vertices parent before child. Reserve one disjoint interval for each rank, of length L=M/n, all in [M,2M], with M a large multiple of n. Rank order and distinctness of labels are then automatic.

A root with no assigned parent has at least L/m−1 choices in its prescribed residue class. An earlier label z can rule out at most 2√M of them, since any accidental square sum is at most 4M. Thus roots are possible once L/m−1 exceeds 2n√M.

For a child with parent label a, choose a positive root u in the prescribed edge-root residue class and let its new label be u²−a. The interval of possible u has length at least L/(4√M); the congruence assumption ensures the desired child-label residue. Thus the number of candidates is at least L/(4m√M)−1. For any earlier nonparent label b≠a, an unwanted contact gives v²−u²=b−a. Each factorization (v−u)(v+u)=b−a gives at most one candidate, so there are at most τ(|b−a|) bad choices. The elementary divisor bound τ(D)≤C_η D^η for every fixed η>0 follows from e+1≤2^e for large primes and absorbing the finitely many small primes into a constant. We exclude at most n C_η M^η candidates this way and another n to avoid all previously used roots. Choose 0<η<1/2 with 1/(1/2−η)≤2+ε, and choose M of size C(n²m)^(1/(1/2−η)). The candidate bound then exceeds both exclusions, and the root case also works. Each pair is checked when its later-assigned vertex is assigned, whether or not this is the larger numerical label.

## Scope and a lower bound

For a marked Hamiltonian spine, put Walecki ranks on the path and choose a prescribed residue pattern satisfying its existing square-contact tests. This now lifts the entire spine with no accidental square contacts and keeps those residues. Since the square-sum guard has now been compiled into labels, it can coexist with **graceful rank** labels. It does not make the actual numeric labels consecutive, and does not bypass the two-largest-differences obstruction for those consecutive labels.

Even a matching gives a quadratic lower bound if its edges are disjoint adjacent pairs in prescribed rank order: every edge sum must be a different square, since they strictly increase along the order. With ⌊n/2⌋ squares below twice the largest label, the largest label is at least ⌊n/2⌋²/2. Closing the exponent gap between this and the uniform n^(4+o(1)) upper bound remains open here.
