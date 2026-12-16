# Finite guard residues still need a comparison mark

The [fractional-guard decoder](https://github.com/eliottcassidy2000/math/blob/a8eb19d233ab7b53a7991ded7e00064c6bd4a4c9/research/gilbreath-single-fractional-guard-mass-decoder.md) and [staggered-depth fault cuts](https://github.com/eliottcassidy2000/math/blob/2ece28bc213292156aae0238d55f09177ac0190c/research/gilbreath-one-guard-staggered-depth-cuts.md) use exact integer reports. A different phenomenon occurs with the [mixed-precision endpoint menu](https://github.com/eliottcassidy2000/math/blob/2fffb5e38b914ce89851c71a252ac038cffaa68f/research/gilbreath-staggered-overlap-mixed-precision-endpoint-criterion.md). Even **all** guard residues at any finite precision can lose the next wall residue on a legal odd-wall tape. An exact ordering mark repairs this particular loss.

Write g_t=1+2x_t for the half-unit guard (twice-scale, then prepend 1), x_t≥0. The wall w_t is positive odd and g_(t+1)=|g_t−2w_t|. Consequently the unique positive odd choice is
```
w_t = 1+x_t+x_(t+1)     if x_t≡x_(t+1) mod 2;
w_t = |x_t−x_(t+1)|     otherwise.
```
Indeed the sum branch gives an odd integer exactly when the two normalized guards have equal parity; in the other case the absolute difference is odd and nonzero. Conversely every finite list of nonnegative x_t beginning x_0=x_1=0 is attainable. Compute w_t by the displayed formula, and build the tape backwards: from a child row a and prescribed odd first parent w, use parent row (w,w+a_0,w+a_0+a_1,…). Each step has a positive odd initial entry and positive even tail; the folds are exact. The formula then reproduces the prescribed guards.

## Exact uncertainty for a named depth

Suppose the two normalized guards are known modulo 2^K, K≥2, even if all other guards are also read at arbitrary finite precisions.
- Equal parity: one possible target residue, the affine sum above.
- Opposite parity with two unpinned depths: exactly the two residues ±(x_t−x_(t+1)). They are distinct because the difference is odd. They are both realizable with *all* the reports unchanged: raise one of the two normalized guards by a sufficiently large multiple of the largest queried power of two, then rebuild the tape. Raise the other one to reverse the comparison. One bit giving the ordering, or enough height information to force it, repairs the ambiguity.
- If one depth is pinned, the unpinned guard is nonnegative and the pinned value in this model is zero, so the sign is already known. In particular this ambiguity does not apply to the first unpinned wall height.

An explicit pair at any finite precision M≥K is normalized guards (0,0,1,0) and (0,0,1,2^M). Their wall lists are (1,1,1) and (1,1,2^M−1). Corresponding first-gap tapes are (1,2,4) and (1,2,2^M+2), by the backwards construction. They agree even on every exact guard value before the final depth. This is an ordered, dynamically realizable ambiguity, not just arbitrary prefix-register data. Neither tape is asserted to come from consecutive primes.

The endpoint-graph criterion still applies after keeping a sign mark: on the equal-parity branch the target uses the sum of the marked x registers, and on the unequal-parity branch it uses a signed difference. To compute a sum with relative reports, include the compensating coefficient at the pinned zero root. This bridge separates modular availability of the two endpoints, orientation of their difference, and the integer height bound on an actual prime wall.
