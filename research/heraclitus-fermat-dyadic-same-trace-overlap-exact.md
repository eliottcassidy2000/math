# Exact dyadic overlap of distinct Fermat square tests

[Hardy's midpoint bands](https://github.com/eliottcassidy2000/math/commit/23bd51e8096250450b65d6ca3d447269fd542662) separate integer solutions at distinct rungs. The [primitive trace sieve](https://github.com/eliottcassidy2000/math/commit/b18eef86b1013e6c748f6584ca4dd1f04f11f750) works at odd primes. At 2 the *joint local* tests have an exact positive overlap, even though their shared integer set is empty.

Let M=2^n≥4 and mark 1≤r≤M/2. The same y=1+2^(2r−1)q is used for the rungs, and the dyadic square condition is y²−1−2^M being a square in Z₂. This is equivalent to the primitive quadratic square because their difference is multiplied by the square 2^(2r). Let q be Haar-uniform in Z₂. All single-rung pass measures at these fixed depths equal μ=1/12 for r=1, or 1/6 for r≥2. Let Δ be the disagreement probability between the rung M and *any* later rung. Then
```
r=1, M=4                 Δ=5/32
r=1, M≥8                 Δ=21·2^(−M−1)
r≥2, 2r=M                Δ=5/16
r≥2, 2r≤M−2              Δ=21·2^(2r−M−4).
```
The common pass measure of M and any nonempty collection of later rungs is **μ−Δ/2**, independent of how many later checks are added. At the deepest r=M/2 with r≥2 the common mass is 1/96; for r=1,M=4 it is 1/192. These are measures of local conditions, not existence of a shared integer trace.

## Shell calculation

Outside the null set y=±1 write y²−1=2^w u with u odd. For an odd Haar-uniform y, w≥3 and P(w=k)=2^(2−k). In a coset y≡1 mod 2^(2r−1), r≥2, w≥2r and P(w=k)=2^(2r−1−k). On every shell u is uniform among odd 2-adic units: y lies on one of the signs ±1+2^(k−1)t with t odd, and u=±t+2^(k−2)t². The derivative is odd, and this bijects the odd residues mod every 2-power (or use the difference factor). The limiting square test for y²−1 passes exactly on even w with u≡1 mod8, giving the stated μ by a geometric sum.

At exponent M the only departures from this limiting test are:
- On w=M−2 (if present), the passing unit changes from 1 to 5 mod8, with no net mass change.
- On w=M, replace u≡1 mod8 by “u−1 is a square.” Within the odd units the latter has mass 1/12; its intersection with u≡1 mod8 has mass 1/48. Indeed v₂(u−1)=2k has probability 2^(−2k) for k≥1, and one quarter of the units on each shell square. The intersection excludes k=1.
- On w=M+1, precisely u≡1 mod4 passes, a gain of half the shell.
- On even w≥M+2, the test rejects the whole limiting passing portion (one quarter each).

All other shells agree: for w<M the new unit is u−2^(M−w), with w required even; for w>M it is 2^(w−M)u−1, square only in the stated first shell. The changes in net mass on w=M and above cancel. The mass gained and lost is therefore equal, and twice the gained mass equals Δ: it is twice (P(w=M−2)/4 + P(w=M)/16 + P(w=M+1)/2), with absent shells assigned zero. This yields the table.

The rung M can pass only with w≤M+1. For any later N≥2M this is strictly below the first altered shell N−2. Thus on the passing set of M, every later rung is literally the limiting square test, proving the joint formula and the claimed symmetric difference by equal masses. As a finite check, enumerating square residues modulo 2^18 at (M,N)=(4,8) and (8,16), for all admissible r, gives precisely the displayed disagreement probabilities; single-pass proportions converge to the Haar values (finite residue tests can admit additional high-valuation points). This is a local fixed-Fermat calculation, not a compositeness proof.
