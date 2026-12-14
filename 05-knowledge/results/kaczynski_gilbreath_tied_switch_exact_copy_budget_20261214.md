# Exact copy budget for one-prime vacancy encodings

[Shannon's single varying-prime construction](https://github.com/eliottcassidy2000/math/commit/95bf16eae1484ce7e9cbf60715074819a4f66f1c) realizes an integer weight table W(x) by tying physical switches to logical bits. Each bonus residue is vacant on a specified subcube. The number of physical switches is not the total number of its literals: opposite literals of the same bit can share **one** movable label. The following is exact when the target prime may be chosen large enough, the union must remain admissible, and each physical switch moves precisely one label between two options tied to one bit.

Take any positive-integer table W on the binary cube. Consider all decompositions

    W = b + Σ_S 1_S,       b≥1,

where the sum is a multiset of nonempty clausal subcubes (partial assignments on any subset of bits). Absorb tautological subcubes into b. Let n_i^0,n_i^1 count the subcubes requiring x_i=0 and x_i=1, respectively. Then the least total physical copy count, with freely chosen large q, is

    min over such decompositions Σ_i max(n_i^0,n_i^1).

The statement concerns the exact integer vacancy table at the chosen prime, not the least denominator for a proportional rational table.

## Lower bound from named residues

A potentially vacant residue survives exactly when each tied bit avoids all options sending a label there. This gives either an empty predicate (discard), a constant predicate (permanent hole), or a subcube of the logical bits. Since admissibility is required for the union of all offset choices, at least one residue is permanently missing. Thus any construction determines a decomposition of the required kind.

A residue requiring x_i=0 must have at least one physical copy of i that hits it at x_i=1; likewise for the opposite literal. One physical copy has at most one destination at each of the two settings. It can pay for at most one residue from each of the two literal lists. Therefore the number of its copies is at least max(n_i^0,n_i^1). This counts distinct residues, not a separate cost for repeated hits at the same residue.

## Achieve the lower bound without spoiling the common first row

Use one bonus residue per subcube. Choose all bonus residues and one additional sink as distinct elements of a three-term-progression-free set modulo a sufficiently large odd prime q. For an explicit choice take 0 and suitable powers of four as nonnegative integers, then take q more than twice their maximum and large enough to leave b unused non-midpoint residues. Distinct endpoints in this set have midpoints outside it: powers of four together with zero have no three-term arithmetic progression, and the large prime prevents modular wrap in the defining equation.

For each bit i pair its two lists as far as possible. One paired physical switch moves between the two bonus residues, with its values set so each destination is hit **when its own required literal fails**. For an unmatched literal use the permanently covered sink for the other destination. The number of switches for this bit is exactly max(n_i^0,n_i^1).

To realize any paired endpoints s,t in one midpoint box, use Shannon's five-label form

    B, B+M, B+M+A or B+3M−A, B+3M, B+4M.

Choose M large even and zero modulo q, B≡(s+t)/2, and A≡(s−t)/2, with 0<A<M and both B,A even. Then the two moving labels land at s,t and all four fixed anchors land at (s+t)/2, which is outside the bonus set and sink. Choose separate large lifts for different boxes. Reserve the b permanent holes away from the finite set of used residues and midpoints; fixed even labels cover the sink and everything else outside the bonus and permanent-hole sets. As in the original box proof, switching any box leaves its entire first-difference row unchanged, including its boundary contacts. In the tied construction the same remains true, and each bonus residue is vacant exactly on its target subcube. If singular-series weights at all primes are wanted, use Shannon's dilation at the other primes after the undilated span is fixed; it leaves the q table unchanged up to relabeling and makes every other local factor independent of the setting.

For example W=1+1_(00)+1_(11) uses four literals in the two bonus subcubes but needs only two physical switches: for each of the two bits, pair its two opposite demands to share a label. Both bits genuinely change the table, so one switch total is impossible. This is a sharp copy argument for the tied one-wheel encoding; it does not assert that minimizing over decompositions is computationally easy, or that the resulting offsets have bounded gaps or occur among consecutive primes.

## Zeros and the exact cost of a common survivor gate

[Shannon's support theorem](https://github.com/eliottcassidy2000/math/commit/1c59a11246fee29fd337f6250df0cce25f0e72d0) says the positive support must be a Boolean subcube S when the surviving bank has a common admissible union. Suppose S fixes ℓ bits. At one varying prime, decompose W restricted to S as a sum of N subcube indicators on its free bits, including at least one tautological term (a residue omitted by all of S). Then the exact copy objective for that decomposition is

    ℓ N + Σ_(free i) max(n_i^0,n_i^1).

Indeed every residue that is vacant anywhere has its full vacancy subcube contained in S (all other weights are zero). Each of the ℓ pinned literals is therefore present in every one of the N residues, with the same sign, and cannot share a wire with another of those N equal-sign demands. On the free bits the pairing theorem applies unchanged. Conversely append the pinned literals to each of the N subcubes and run the same endpoint construction; the tautological term on S supplies the common missing class. This proves equality after minimizing over such decompositions. For a proper support subcube with W constant b on it, the sharp cost is ℓ b: at least b residues are vacant simultaneously in each surviving setting, and b copies of the survivor subcube attain it. This does not apply to schemes that put some zero-weight constraints at a different prime.
