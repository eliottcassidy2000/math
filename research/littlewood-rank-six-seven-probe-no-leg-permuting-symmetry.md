# A passing rank-six corner has no leg-permuting symmetry, even twisted

Combine the [null-partner degree test](./cauchy-tower-rank-six-seven-probe-null-permutation-degrees.md), the [three matched tensor legs](./euclid-tower-rank-six-probes-bilinear-kernel-permutations.md), and the [trivial leg-preserving stabilizer](./hadamard-rank-six-probes-no-fixed-free-jordan-involution.md). Then a passing corner has **trivial full linear stabilizer**, allowing arbitrary independent linear charts *and* any permutation of its three legs. The cyclic, cyclic-with-twist, and transposed-with-twist possibilities are excluded. This is a necessary condition on seven-probe witnesses, not a proof that there is no witness; asymmetric designs remain open.

## The degree labels forbid any cycle of the legs

Use legs V for the address, X for the inputs of the complementary corner, and Z for its output dual. Zero contractions pair the nonzero vectors of each of the three leg pairs by a permutation, extended by zero at zero. By the two-border degree test, the degrees on VX and VZ are exactly five, in either direction. On XZ both degrees are at most four: its matching is the relative kernel permutation. These are degrees of Boolean maps, unchanged by independent invertible linear changes of source and target. Thus any symmetry, even with a nontrivial change of chart, must preserve the unique low-degree edge XZ. The only nonidentity permutation of legs it could induce is the transposition (XZ).

In particular the cyclic case does not need a search or a normal form for the twist. The two scalar borders have already distinguished the bank-address leg intrinsically.

## A transposition has no hidden fixed-leg twist

By the [leg-preserving exclusion](./hadamard-rank-six-probes-no-fixed-free-jordan-involution.md), the square of a putative transposition is the identity. The two coordinate maps on the exchanged legs are therefore inverse; transport a basis along one of them and identify those legs with the same binary space W. The action now has the form (v,x,z)↦(Sv,z,x), with S an involution on V. Write B(v) for the bilinear matrix on W×W. Invariance says B(Sv)=B(v)^T. If S≠I there is a nonzero u=(S+I)v and then
```
B(u)=B(v)+B(v)^T
```
is alternating, hence of even rank. This contradicts the rank-five condition. Therefore S=I: no fixed-leg twist survives.

## The untwisted transposition is impossible on its own

All B(v) would now be symmetric. The assignment v↦diag B(v) is a linear isomorphism V→W*: a nonzero vector in its kernel would give an alternating rank-five slice. On the other hand the matching W→W given by T(−,x,z)=0 is an involution, because this trilinear expression is symmetric in x,z. There are 63 nonzero vectors, so the involution fixes some x≠0. Then T(−,x,x)=0. In characteristic two this is diag B(v) evaluated on x, for every v, impossible since the diagonal map is onto. This strengthens the [full symmetry test](./euler-rank-six-probe-no-symmetric-three-leg-chart.md): a single transposition suffices, once arbitrary fixed-leg action is accounted for.

**Implication for searches.** Do not restrict a proposed rank-six seven-probe corner to a cyclic tensor or any other nonidentity permutation class. The full orbit of any witness under independent chart changes and leg permutations would have trivial stabilizer. If we keep the readout borders as named data, only permutations that preserve the intrinsically defined address leg are even candidates for that equivalence. These facts address the finite seven-probe obstruction, not the separate automorphism-tower halting conjecture.
