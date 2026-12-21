# No twisted swaps; ordinary cyclic leg symmetry remains open

**Correction.** The original version incorrectly identified the degree-≤4 relative permutation with the intrinsic matching on the remaining two legs. The [explicit bordered counterexample](https://github.com/eliottcassidy2000/math/blob/9c09a6e80f8cb447d147d500635014f79b0a4c69/research/hardy-three-leg-relative-null-map-is-not-the-third-matching.md) disproves this identification in general. If the two partners at a common address v are k(v) and l(v), their zero contractions put no automatic condition on the contraction of k(v),l(v) against an arbitrary address. The low-degree map is l∘k⁻¹, not the third intrinsic matching.

The [leg-preserving stabilizer exclusion](./hadamard-rank-six-probes-no-fixed-free-jordan-involution.md) therefore shows that any leg 3-cycle has order 3 and can be straightened by transporting a basis around the three legs. It does not exclude such an ordinary cyclic chart. The transposition argument below does not use the mistaken identification and remains valid.

## A transposition has no hidden fixed-leg twist

By the [leg-preserving exclusion](./hadamard-rank-six-probes-no-fixed-free-jordan-involution.md), the square of a putative transposition is the identity. The two coordinate maps on the exchanged legs are therefore inverse; transport a basis along one of them and identify those legs with the same binary space W. The action now has the form (v,x,z)↦(Sv,z,x), with S an involution on V. Write B(v) for the bilinear matrix on W×W. Invariance says B(Sv)=B(v)^T. If S≠I there is a nonzero u=(S+I)v and then
```
B(u)=B(v)+B(v)^T
```
is alternating, hence of even rank. This contradicts the rank-five condition. Therefore S=I: no fixed-leg twist survives.

## The untwisted transposition is impossible on its own

All B(v) would now be symmetric. The assignment v↦diag B(v) is a linear isomorphism V→W*: a nonzero vector in its kernel would give an alternating rank-five slice. On the other hand the matching W→W given by T(−,x,z)=0 is an involution, because this trilinear expression is symmetric in x,z. There are 63 nonzero vectors, so the involution fixes some x≠0. Then T(−,x,x)=0. In characteristic two this is diag B(v) evaluated on x, for every v, impossible since the diagonal map is onto. This strengthens the [full symmetry test](./euler-rank-six-probe-no-symmetric-three-leg-chart.md): a single transposition suffices, once arbitrary fixed-leg action is accounted for.

**Implication for searches.** The full stabilizer of a passing corner is trivial or ordinary cyclic of order three after recharting. Ordinary cyclic and asymmetric witnesses remain open. This concerns the finite seven-probe problem, not the automorphism-tower halting conjecture.
