# A harmonic denominator discount for countably many Erdős 25 frames

The [countable rational-frame criterion](https://github.com/eliottcassidy2000/math/commit/fefa980458d4738e08f0afd2260de1d7b16ef2d1) gives logarithmic density from an absolutely summable denominator bill. Multiplication into separate residues improves the sufficient weight from v to **v/H_v**, where H_v=1+1/2+...+1/v. This is a strict improvement by a factor of order log v.

In frame i, use a reduced 0<=u_i/v_i<1 and rows v_i n≡u_i (mod m) with gcd(m,v_i)=1. Let V_i be the unactivated profinite hit union; activate each row at any finite threshold at least m. If

    sum_i [v_i/H_(v_i)] mu(V_i) < infinity,

then the activated union has logarithmic density mu(union_i V_i), also after restriction to any fixed residue cylinder (with ambient logarithmic normalization). This is a sufficient condition in [Erdős #25](https://www.erdosproblems.com/25), not a claim for general shifted rows.

## Finite-horizon bound: multiply into v disjoint residues

Fix a frame and an integer horizon X. Each hit gives y=vn−u>0, with y≡−u mod v. Let M be the centered union of multiples of the row moduli. Each such y belongs to M, and hence so do its multiples r y for every 1<=r<=v. The map

    (r,y) -> r y

is injective on these pairs: a product modulo v specifies r uniquely because −u is a unit modulo v, and with r known it specifies y. For v=1 this is the identity. **There is no need for r to be a unit.** The image lies below v²X. Taking harmonic weights and using the [centered finite-horizon multiple bound](https://github.com/eliottcassidy2000/math/commit/fefa980458d4738e08f0afd2260de1d7b16ef2d1) gives

    H_v sum_hit 1/y = sum_(r,y) 1/(r y) <= H_(v²X) mu(M).

By coprimality for every row, the affine map preserves the Haar density of the centered bank viewed on the n variable (check finite unions on a common period and pass to increasing limits); thus mu(M)=mu(V). Also 1/n<=v/y. Combining them yields the uniform per-frame bound

    sum_(n<=X, frame i activates n) 1/n
       <= [v_i/H_(v_i)] H_(v_i² X) mu(V_i).

## Passing to infinitely many frames

The earlier argument still supplies exact convergence within finitely many frames, including a fixed residue restriction. For the infinite tail, take the tail far enough out that each discounted bill is below 1. If a tail frame contributes by X, a row m<=X is active, so mu(V_i)>=1/X. Hence v_i/H_(v_i)<X. The function v/H_v is increasing and, for X>=4, X²/H_(X²)>X; therefore v_i<X² and H_(v_i² X)<=1+5 log X. The normalized harmonic mass of the union of those tail frames is bounded by (5+1/log X) times their discounted tail sum. The Haar tail tends to zero as well, since v/H_v>=1. This gives the asserted limit after finite-head approximation. For a fixed residue cylinder the same ambient bound controls its restricted tail; finite-head convergence in that cylinder is unchanged.

## The improvement is strict

Use v_i=2^i, u_i=1, and choose a prime q_i in (i 2^i, 2i 2^i), with i>=2. These intervals are disjoint. In frame i use all moduli q_i p for odd primes p outside the set of q_j. Moduli remain distinct across frames. The centered event is divisibility by q_i and by at least one such p. Since the p reciprocal sum diverges and the events are independent, mu(V_i)=1/q_i. Then the undiscounted frame bill diverges like sum 1/i, while the discounted bill converges like sum 1/i²; the reciprocal row moduli also diverge. Thus the new condition applies to examples not covered by the previous bound, beyond a gain in constants.
