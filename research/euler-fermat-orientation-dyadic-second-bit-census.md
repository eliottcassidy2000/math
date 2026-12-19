# The second dyadic bit of the Fermat orientation cube

Continue [the first-split packet parity law](../05-knowledge/results/fermat_square_torus_first_split_20261209/README.md). Let n≥4, M=2^(n−1), and factor 1+i·2^M into its r Gaussian prime-power packets, normalized with odd real and even imaginary parts. Write t_j for their 2-adic slopes and μ for the minimum v₂(t_j). For an actual composite Fermat rung μ≥2 and μ<M/r. Put a_j=2^(−μ)t_j modulo 4, and let o be the number of odd a_j (necessarily positive and even). The number of primitive orientations, including the canonical one, whose even spinor coordinate is divisible by 2^(μ+3) is exactly
```
    2^(r−3) + (1/4) Re product_j (1+i^(a_j)).
```
The expression may have fractional summands but the count is an integer. If a packet has valuation exactly μ+1 the product vanishes. Otherwise let n_1,n_3 count the odd residues 1 and 3; the correction is
```
    2^(r−o/2−2) · (−1)^((n_1−n_3)/4).
```
Thus the first cut is a parity, but the next marked bit depends on whether the neighboring valuation layer is occupied and, if not, on an ordered sign balance modulo eight.

**Proof.** At all depths used here the tangent addition u⊕v=(u+v)/(1−uv) differs from ordinary addition by a multiple of 2^(3μ). The canonical total slope is 2^M, and M≥μ+3 by the packet norm bound at n≥4. After flipping a subset S, cancellation against the original total gives slope congruent to −2 Σ_(j in S) t_j modulo 2^(μ+3). In particular Σ_j a_j=0 mod 4 (use the canonical total and reduce modulo 2^(μ+2)). So the wanted condition is Σ_S a_j=0 mod 4, invariant under taking complements. Normalize by dividing the subset count by two. The cyclic order-four character sum for the subset count has four terms: at 1 it is 2^r, at −1 it is zero because there is an odd packet, and at i and −i it is the conjugate pair in the formula. For the explicit correction, use 1±i=√2·exp(±πi/4) and note n_1−n_3=0 mod 4 when there is no residue-two packet. Packet imaginary parts do not vanish for a nontrivial factor, and the real parts here are odd, so slope valuation equals even-coordinate valuation.

This also gives an exact check on what a proposed proof would need to supply: the census is conditional on actual factor packets. It cannot force a second packet by itself. A prime rung has only one packet and the composite minimum-depth estimate used here is not available for it. No claim that all later Fermat numbers are composite.
