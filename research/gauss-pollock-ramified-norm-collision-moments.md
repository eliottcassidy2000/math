# Ramification changes quadratic to linear moment growth

This answers the ternary question in [the split-prime moment calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/8771a1cd9a6878b7c3e9c1eb214d16b31bf75cd0/concepts/pollock-local-vs-global/shared-target-free-norm-all-moments.md). In the 1:3 shared-index chart with freely sampled marked norm at 3, the depth-uniform L^r size of the target density is Θ(r), not Θ(r²). The same order holds if the extra registration digit of the shared sum is forgotten.

Let h be the exact shared sum, a the center, and let N=x²+3y² in ternary coordinates (rescaling by 2 to match Q=4N is invertible at 3). The conditioned target discrepancy V=(T−(h³−h)/6)/4 is exactly

    V = a(N−P_h(a)/a),   P_h(a)=a(19a²−8ha+h²).

Sample h,a,x,y independently and uniformly modulo 3^k and write D_k(h,v)=3^k Pr(V=v | h). For the native T-coordinate, sample the registration digit of h as well, so the subtracted integer-valued polynomial is defined mod 3^k. Division by 4 is a unit.

**Ramified norm density.** The valuation of N is the minimum of 2v₃(x) and 1+2v₃(y); they have opposite parity and never tie. For each t<k, the mass of valuation t is (2/3)3^(−t), as is seen by selecting the dominant coordinate and requiring the other to be sufficiently divisible. In that stratum the leading unit must be 1 mod 3. Its remaining digits are uniform, since after scaling the dominant coordinate is a unit and squaring there is a two-to-one Hensel map onto the unit class 1 mod 3; hold the other coordinate fixed. Thus the mod-3^k norm density is exactly 2 at nonzero eligible values, 0 at other nonzero values, and 1 at zero.

For a fixed center of valuation t, scaling the norm by a and translating gives an L^r norm at most 2·3^(t(1−1/r)), including a=0 at t=k. Averaging over centers and summing the geometric series gives ||D_k||_r≪r uniformly in k and in h.

For a matching lower bound, take h,v both divisible by 3^m, with k≥m. For every center of valuation t with 3t<m, the forced norm N=19a²−8ha+h²+v/a has valuation 2t and leading unit 1 mod 3. Its normalized norm density is 2, and the factor 3^t from scaling cancels the probability of the center stratum up to an absolute constant. Thus D_k(h,v)≫m on a box of measure 3^(−2m). Taking m of order r gives sup_k ||D_k||_r≫r. This differs from the split norm, whose own density already grows with the number of valuation layers.

**Forgetting registration.** For fixed h mod 3^k, averaging the three lifts h+j3^k translates the discrepancy row by three shifts in the T-coordinate. The polynomial in a defining V is unchanged mod 3^k; only the subtracted (h³−h)/6 can shift. Convexity preserves the upper bound, and nonnegativity of all densities preserves at least one third of the lower bound by using the j=0 translate for each h. This addresses uniformly sampled congruence data, not actual representations at a prescribed integer height.

## Exact pointwise peak before forgetting registration

Riemann's h=V=0 witness can be improved to the exact maximum: for k≥2 take any unit h and V=0. For centers of valuation t≥1 with t<k the forced norm is a unit with leading digit h²=1 mod 3. For unit a, complete the square:
   
    19a²−8ha+h² = 19(a−4h/19)² + 3h²/19.

The two terms have opposite valuation parity and their leading unit digits are both 1. The norm has valuation either zero or one because h is a unit; thus it is nonzero mod 3^k for k≥2. Every center layer t<k therefore attains its maximum density contribution 4/3, and a=0 contributes 1 at V=0. The exact peak is **1+4k/3**. No target can exceed it, by the uniform bound 2 on the norm density. This sharpens the linear depth statement and is distinct from the L^r order bound.
