# Two spare periods are readable from one Collatz endpoint; three can cancel

**Scope: proved finite-history readout, on both signed rails.** Use the usual table chart `4x+s`, `s=±1`, where an odd hop is (x_i=(3x_{i-1}+s)/2^{k_i}). This extends the [single missing boundary](./collatz-missing-odd-boundary-winding-tariff.md) to an arbitrarily long block of missing boundaries. The low-period classes are supplied, as in the [named composition fiber](./weil-collatz-unrestricted-ternary-checkpoint-composition-fibers.md); they are not extracted from the sparse endpoints.

Fix E≥1, r≥2, P=2·3^(E−1), and representatives a_i in [1,P]. Write k_i=a_i+Pb_i with b_i≥0 and fixed B=sum b_i. Supply the input modulo 3^E, the a_i, and the total duration K=sum k_i. For B=1 or 2, a *single* terminal read modulo 3^(E+d), 0≤d≤r−1, determines exactly the last d loads and the total on the other positions. This precision is sharp: E+r−1 trits are necessary and sufficient to recover the full load vector uniformly. Three loads need not be recoverable at that precision even when r=3. In fact the three-load collision below holds to about twice the original precision.

## One carry and the rightmost differing prefix

Let S_i=k_1+…+k_i, S_0=0. The endpoint formula is

    2^K x_r = 3^r x_0 + s C,     C = Σ_(i=0)^(r−1) 3^(r−1−i) 2^S_i.

For two loads b,b′ define Δ_i=Σ_(j≤i)(b_j−b′_j). Each nonzero difference term at i has valuation E+r−1−i+v_3(Δ_i), since 2 has order P modulo 3^E and v_3(2^(PΔ)−1)=E+v_3(Δ). This follows by factoring successive cubes starting at 2²−1=3. Negative differences have the same valuation by exchanging the schedules.

For B≤2, every nonzero Δ_i is a ternary unit. Thus, if ℓ is the rightmost coordinate where b and b′ differ, the term i=ℓ−1 is the unique least-valuation term and the carry difference has valuation E+r−ℓ. The uncertain input contributes only at valuation ≥E+r and cannot alter this answer. Consequently two schedules agree at terminal precision E+d iff their last d loads agree. By moving one spare period between the first two positions we get the uniform sharpness claim.

More generally if input is known to S trits and output to H trits, two prescribed carries have the same possible endpoint receipts exactly when they agree modulo 3^min(H,S+r). The reason is that varying the common input residue class adds precisely the subgroup of multiples of 3^(S+r). This is about comparing classes, not evaluating two words at a single positive seed.

## A three-load cancellation on a persistent marked block

Set q=3^(E−1), P=2q, and all a_i=q. Compare

    (k_1,k_2,k_3) = (q+P,q+2P,q)   vs   (q,q,q+3P).

Both have the same duration 9q and preserve the zero mark of 4x+s mod 3^E, since 2^q≡−1 mod 3^E. Put w=2^q and z=w². Their constant-carry difference is

    w(z−1)[3+w(1+z+z²)]
      = w(z−1)(w+1)(w^4−w^3+2w²−2w+3).

Here v_3(z−1)=v_3(w+1)=E. The last factor is 9 modulo 3^E, so for E≥3 the valuation is **2E+2**. At E=1,2 direct substitution gives 3 and 7 respectively. Thus the two placements agree at the nominal full-recovery precision E+2 for every E, despite their differing final loads and different numbers of hops carrying any spare period. For the higher-precision collision impose the same start residue to at least max(E,v_3(C−C′)+1−3) trits; then the exact separation is at the next trit after the stated valuation.

For realizability on both rails, backsolve the named odd hops from terminal oddness. This fixes one seed class modulo 2^(K+1), since 3 is odd and each backward hop adds k_i bits. CRT lets one prescribe any desired ternary seed lift at the same time and choose the seed positive. For E=2 the schedules (9,15,3) and (3,3,21) occur on the plus rail as

    678927328085 → 3978089813 → 364205 → 136577
    1309482835661 → 491056063373 → 184146023765 → 263423.

Both start at 1640 mod 6561. The endpoints differ by 126846 = 58·2187, so they coincide through seven ternary digits and differ at the eighth. Unlike a literal read of the exact table size, a low ternary read can lose the placement even though every named low checkpoint agrees.

A separate exact replay compared 12,480 pairs at E=1,…,5, r=2,…,9 and B=1,2, using a_i=1+((i−1) mod P). It found exactly the valuation above for every pair.

## Archive links and proof boundary

The [old early-reroute calculation](../05-knowledge/results/collatz_early_reroute_20261004.md) exploits a single lifted cancellation to steer one branch. Its counterpart here is the *tie* of competing valuations from different hop slots. The [growing-window atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/9953a18242cdf48b0cf8c2fdf50b0747e68ced98/concepts/same-address-descent/collatz-growing-ternary-checkpoint-fault-tariff.md) prices externally named reads; this result computes which positions are visible from the terminal affine carry instead. The separation of a parity cylinder from integer behavior is consistent with [Bernstein–Lagarias](https://websites.umich.edu/~lagarias/doc/bernstein.pdf), §1. No return to a mark, bounded placement budget along an arbitrary positive orbit, or global descent is claimed.
