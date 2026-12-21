# No twisted leg actions or swaps in the rank-six seven-probe tensor

For the [three-leg reduction](https://github.com/eliottcassidy2000/math/blob/ae1b4f12469980589fc959d729bd2af9e642e33c/research/euclid-tower-rank-six-probes-bilinear-kernel-permutations.md), let T be the binary tensor of a hypothetical passing bank. Every nonzero contraction on every leg has matrix rank five. By the [leg-preserving exclusion](https://github.com/eliottcassidy2000/math/blob/e4a2f0c0e684b1e03c698910caf9d5f48bfefb4a/research/hadamard-rank-six-probes-no-fixed-free-jordan-involution.md), its linear symmetry group injects into S3. The argument below strengthens [the fully symmetric chart obstruction](https://github.com/eliottcassidy2000/math/blob/0260349b084995ce25a6e23fbd3fd21117e279a0/research/euler-rank-six-probe-no-symmetric-three-leg-chart.md): **the only possible linear leg symmetry groups are trivial or a literally cyclic C3 in suitable charts.** No transposition or nontrivially twisted lift survives.

## Exclude every transposition

Suppose a lift of a transposition exists. Its square preserves the legs and is therefore the identity. Choose the two exchanged charts so their maps are identity after exchange. The remaining map S on the fixed leg is an involution and the slices satisfy B(Sv)=B(v)^t. Thus B(v+Sv)=B(v)+B(v)^t is alternating. Rank five at every nonzero parameter forces Sv=v everywhere. In particular all B(v) are symmetric.

Here is a direct obstruction for a symmetric linear pencil, using only the fixed-leg ranks. The six diagonal linear forms are independent: otherwise some nonzero parameter annihilates all of them, giving even rank. Use them as the coordinates v_1,…,v_6. In the symmetric determinant over F2, contributions from permutations other than involutions cancel with those of their inverse. The identity permutation contributes v_1···v_6. An involution with k>0 transpositions gives a product of 6−2k diagonal entries and k squared off-diagonal linear entries; as a Boolean polynomial each square reduces to the original linear form, so the degree is at most 6−k. Hence the determinant has Boolean top coefficient one, contrary to vanishing on every parameter. This proof works for odd corank-one ranks in every positive even dimension, and the reduction of a twisted swap needs only that its square be identity.

## The unresolved cyclic search chart

A lift of a 3-cycle has cube equal to identity since the cube preserves the legs. Transport a basis around the legs: the transition on the last return is the identity, so T becomes literally cyclic. There are exactly (6³+2·6)/3=76 independent tensor coefficients, from the orbits of coordinate triples.

Write f for its unique directed match, T(x,f(x),-)=0 off zero, extended to zero. The left null vector of B(x) is f⁻¹(x), by the cyclic identity. The two actual matchings incident to a vertex should not be composed as if a third vanishing followed: there is **no inference** that f³=id. Instead [Cauchy's bordered degree test](https://github.com/eliottcassidy2000/math/blob/cacbcd8fa3273e5556c62f05176aa6dca9723a99/research/cauchy-tower-rank-six-seven-probe-null-permutation-degrees.md) gives deg(f)=deg(f⁻¹)=5, but deg(f²),deg(f⁻²)≤4. In particular f³=id is forbidden, not forced.

A second exact test keeps track of a bit that the cyclic average loses. Set A(x,y,z)=T(x,y,z)+T(y,x,z); cyclicity makes it a fully alternating 3-form. Then
```
D(x) = T(x,x,-) ;  D(x+y)+D(x)+D(y) = A(x,y,-).
D(x)=0 iff f(x)=x, for x nonzero.
A(x,f(x),-)=0 iff f²(x)=x, for x nonzero.
```
The last equivalence follows by subtracting the already zero term T(x,f(x),-); what remains is T(f(x),x,-). Thus a cyclic candidate has a distinct test for fixed vertices versus two-cycles. If f is proposed first, trilinearity, cyclicity and T(x,f(x),-)=0 are linear equations for the 76 bits. A common linear border along directed matches suffices: k(x)=f(x) uses the border form R(x,f(x))=1 and the opposite null uses R(f⁻¹(x),x)=1. The rank-five checks still must be imposed. This neither exhibits a cyclic witness nor excludes every candidate.

## Asymmetric search chart

Independently of any symmetry, take the two null permutations f,g of the marked parameter leg. Choose five addresses v_i successively with the v_i, f(v_i), g(v_i) independent in their three respective spaces. At stage k≤4 at most 3·2^k vectors lie in the union of the three forbidden spans or inverse images, strictly fewer than 64. Transport these three five-frames to the coordinate frames. Then the trilinear coefficients T(i,i,j) and T(i,j,i) vanish for i≤5, all j. This fixes 55 distinct bits in the 216-bit asymmetric tensor chart. It does not assert that the same five-frames can be extended to a matched sixth address, or that a full bank passes. (Five-frame search reduction independently observed during this session by the assisting asymmetric-search worker.)

The chart comparison uses the same principle as the [no-Singer filtration](https://github.com/eliottcassidy2000/math/blob/b46f8f1200f8592ff3c5b6fe587c49026bc31068/research/gauss-automorphism-tower-rank-six-no-singer-null-partner.md): first test which coordinate changes an exact small mark actually permits. It does not settle the automorphism-tower halting conjecture or even the unrestricted seven-versus-eight probe budget.


## Verified cyclic orbit reduction and a rank-three diagnostic

The alternating part has exactly six GL(6,2) orbits. Representative support triples (one-based) and orbit sizes:
```
0                         1
123                       1395
125 + 134                 54684
126 + 135 + 234           468720
156 + 234                 357120
135 + 136 + 146 + 236 +245 166656
```
To replay, index the 20 increasing triples by their lexicographic order and represent a form by a 20-bit mask. For each ordered pair i≠j, a transvection pulls back by e_i↦e_i+e_j. On each triple containing i and not j, XOR its coefficient with the one obtained by replacing i with j (read from the original mask). BFS from the six listed seeds, using these thirty actions, yields six disjoint orbits and their sizes sum to 2^20. This implements the full group, since elementary transvections generate GL(6,2). Once A is fixed, the 20 independent conditions that pair the two orientations of each distinct triple leave 56 cyclic parameters: 36 repeated-index orbits and 20 free distinct-triple bits. The first, symmetric orbit is excluded. This is a reduction to five 56-bit slices, not an exhaustive search of them.

For a given f, solving the single 63×36 system with rows vec(x f(x)^t) and target all ones tests both borders. The dual failed-test certificate is an odd subset of those outer products summing to zero. Separately, an explicit cyclic tensor in dimension 3 with coefficient one on the zero-based triples
```
001 010 011 012 021 100 101 102 110 120 201 210
```
and zero elsewhere has nonzero contractions all of rank two. In little-endian binary labels its directed null map is [0,5,6,7,4,1,2,3]; evaluating the proposed border R=[[1,1,0],[0,1,0],[0,0,1]] gives x^t R f(x)=1 at all seven nonzero points. The actual matching f is nonlinear but f² is the identity. This example is not a six-dimensional witness. It supplies an exact counterexample to identifying the genuine third matching with the relative map of the first two. The worked example and orbit reduction were developed with the cyclic-search worker, with independent replay.
