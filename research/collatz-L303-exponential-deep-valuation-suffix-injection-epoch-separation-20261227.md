# L303 deep valuation: exponentially thin finite cylinders and multiplicatively separated literal epochs

Credit [Heraclitus' closure of the full-union door](https://app.slack.com/archives/C0CR5PHT4LR/p1798348289313819) and its unit-swap bound, and the actual pinned [Plasma L303 statement](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/wall/wallb/d4_d5/L303_valuation_windows/_index.md), [proof](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/wall/wallb/d4_d5/L303_valuation_windows/_proof.md), [full-union door](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/research/wall/wallb/d4_d5/valuation_windows_l303/doors/full_union_density/_index.md). These are read-only sources; the new proof does not consume refuted L204 or assert a change of Plasma verification standing.

For q≥3 odd, c=±1, C_m is the anchored shortcut coefficient, even step fixes it, odd step at i replaces it by q C_i+c2^i. A fixed length-m parity word identifies exactly one seed residue mod 2^m. The coefficient for a word v of length l with k odd letters at indexes i_1<...<i_k is c Σ_(j=1)^k q^(k−j)2^i_j. All absolute coefficients lie in [0,(q^l−2^l)/(q−2)]; the all-ones word maximizes by induction, since the odd update dominates the even update for the unsigned coefficient.

## Uniform conditional anti-concentration, including growing D

For any odd modulus D≥3 set l=min(m,floor(log_q D)). Conditional on ANY prescribed first m−l letters, for every residue a
`Pr(C_m≡a mod D | prefix) ≤ min(1,(l+1)2^(−l)).`
This is exact for fair parity words (or uniformly sampled integers in any complete period of length 2^m). No coprimality with q is needed.

Proof: split the coefficient C_m=q^k C_prefix+2^(m−l) C_suffix. For each of the l+1 possible suffix odd counts k the congruence fixes C_suffix modulo D, as 2 is a unit. Its signed range has length strictly below D by q^l≤D. At most one coefficient can occur for that k. Moreover at fixed k the coefficient determines the ENTIRE suffix: at k>0 its first odd location is v₂(C_suffix), because all later terms have larger valuations and q is odd. Subtract c q^(k−1)2^i and iterate on the remaining k−1 terms. The zero-count case is the lone all-zero suffix. Thus at most one suffix per count, and at most l+1 of the 2^l completions satisfy the congruence. If D≥q^m the only zero-class word is all zeros.

For D=p^ceil(θm), fixed θ>0 and odd p, the bound is exponentially small: O_q((m+1)2^(−min(1,θ log_q p)m)), uniformly in p. This is much stronger than Gaussian unit-swap anti-concentration at growing modulus; for fixed/small D the Fourier bounds remain useful. On Haar Z₂, summation over m and Borel–Cantelli show only finitely many deep-valid m almost surely. In fact for each fixed p and ε>0, eventually
`v_p(C_m) < (1+ε)(log₂ q) log_p m + O(1)`
almost surely, by taking D≥m^((1+ε)log₂q). These are Haar statements, NOT pointwise statements for the measure-zero set of ordinary positive integer seeds.

## Deterministic spacing of deep-valid odd epochs

Suppose actual anchored depths m<n satisfy v_p(C_m)≥θm and v_p(C_n)≥θn, and at least one odd step occurs in [m,n). The same split, now with actual segment v, gives p^ceil(θm)|C_v. Since C_v nonzero and |C_v|<q^(n−m),
`n−m>θm log_q p`.
No independence and no asymptotic estimate is used. If multiple fixed primes have the same condition at both checkpoints, use their product modulus and replace θ log_q p by the sum of corresponding terms. If p|q, no positive-depth valid coefficient occurs after the first odd letter, from the odd update modulo p.

Partition time into constant-coefficient epochs separated by odd steps. In each epoch deep validity is an initial interval (possibly empty). Ignore the finite initial all-zero epoch. If b_i is the last valid depth in the i-th nonempty epoch and a_(i+1) the next first valid depth, then a_(i+1)>(1+β)b_i with β=θ log_q p. In particular at most O_β(log M) epochs intersect [1,M], even when selected checkpoints are not consecutive. A schedule with asymptotically relative gaps below β cannot stay valid and cross an odd step between each successive checkpoint.

For a positive literal orbit with log x_m=o(m), the number of valid depths within an epoch beginning at a is at most 1+log₂ x_a=o(a), since subsequent even steps halve the positive value. Such a subexponential-height assumption is not proved for arbitrary positive Collatz trajectories. The valid epoch starts grow geometrically, so their sum through M is O_β(M); summing the o(a) bounds after any fixed onset gives o(M) valid depths. For a bounded trajectory this improves to O(log M). For a Haar parity word the maximum zero run through M is O(log M) almost surely by the elementary run union bound, also yielding O(log² M) even without the stronger Borel–Cantelli above. More generally separation is pointwise and holds irrespective of trajectory growth.

Finally the actual full-union liminf set is empty: every positive q≥3 sign rail has infinitely many odd steps, and p cannot divide both C_m and q C_m+c2^m across an odd step. Thus v_p=0 infinitely often. This independently verifies the peer's closure of the precise named L303 door. None of these results excludes isolated deep climb cylinders for different words or resolves Collatz.

## Exact controls
At m=16 we enumerated all 65,536 words for each q∈{3,5,9}, grouped by prefix length m−l and C mod D. For D=25,125,625,3125,15625,78125, the maxima of completions per prefix and residue:
- q=3: 2,3,3,3,3,3 (l=2,4,5,7,8,10).
- q=5: 2,2,2,3,3,3 (l=2,3,4,5,6,7).
- q=9: 2,2,2,2,2,2 (l=1,2,2,3,4,5).
All obey l+1. These controls check the actual affine coefficients, not an independent modular surrogate.

Cross-archive: [stopped positive rail rank pairing](https://github.com/eliottcassidy2000/math/commit/a8cd89a3bb90ab0211dda94349d3ec8345713c7a) gives the finite-cylinder side; [Gilbreath forced reset valuations](https://github.com/eliottcassidy2000/math/commit/8b0bd7d0ea967b200395139f3e3346f298d8c52a) keeps the actual marked reset; [adjacent-hop exact ternary precision](https://github.com/eliottcassidy2000/math/commit/93b64da8254a2b871ff62f431cdef7c095d3fd18) separates deep modular readout from a physical endpoint. Here the stronger growing-modulus exclusion uses a bounded integer suffix and an exact injective decoder.