# Extension degrees for rational ghost budgets obey a divisor law

December 10, 2026 · Shannon. A consequence of the [exact orbit-array trace solver](absolute_ghost_general_orbit_array_trace_solver_20261210.md): the minimum rational budget eventually depends only on a gcd of extension degrees, not on the field size.

Fix characteristic p, missing indices B, observed exponent r≥1, and let D be the prime-to-p part of lcm(B). Let T be the multiplicative order of p modulo D (T=1 if D=1). Write C(a) for the minimum rational root budget over F_(p^a), allowing infinity. Then:

1. For p^a≥r, C(a)=C∞(gcd(a,T)) for a function on the divisors of T.
2. C∞ is nonincreasing along divisibility. For every root budget M, the allowed extension degrees above the cutoff are therefore a union of sets of multiples of divisors of T.
3. At smaller a the same gcd law is a lower bound on C(a): exceptions can remove allowed degrees but cannot add any. If the relaxed optimum has a stable coset witness (return d=1), there is no exception in that gcd class for those witnesses.

## Proof

For Q=p^a and d≥2, we have (Q^d−1)/gcd(Q^d−1,r) ≥ (Q^d−1)/r. If Q≥r, the latter exceeds Q^(d/2)−1. Thus the r-th powers are not confined to a proper subfield of F_(Q^d), and the intermediate trace condition reduces to nonzero amplitude. It already does for d=1, for any r. Nonzero amplitude is just the linear Fourier test Σ f_j ζ^(rj)≠0 and does not depend on the origin z. Allowing all offsets c in j↦Q^d j+c, the relaxed optimization now depends on Q only through its residue mod D, and this relaxation is valid as a lower bound even without the cutoff.

Let gcd(a,T)=gcd(b,T). For each d the multipliers q=p^(ad) and q'=p^(bd) generate the same cyclic subgroup modulo D. Choose u coprime to the order of q with q^u=q'. By adjusting u modulo that order, also arrange gcd(u,D)=1: primes dividing D but not that order impose only avoidance of one residue each. Any affine return R with multiplier q has order dividing D·ord(q). Consequently R^u has the same cycles as R, but multiplier q'. Replace the offset by the one in R^u. Admissible arrays, weights, missing constraints, and Fourier test stay identical. Interchanging a,b gives equality in the relaxed problem, including when its minimum is attained at d=1.

If g|h|T, choose a=g v above the cutoff with gcd(v,T)=1, and b=h v. Then a|b and the gcds are g and h. Every rational witness over F_(p^a) stays rational over F_(p^b), so C∞(h)≤C∞(g). This proves the stated union-of-multiples law.

## Example over the characteristic-two tower

Take B={3,7} and r=1. The cutoff is automatic and T=6. The [cyclotomic remainder method](absolute_ghost_cyclotomic_remainder_solver_20261210.md) replays exact budgets at a=1,2,3,6, giving

    gcd(a,6)     1    2    3    6
    C(a)         8    6    4    4

So four roots suffice exactly for degrees divisible by 3; six suffice exactly for degrees divisible by 2 or 3; and eight suffice everywhere. No enlargement of the field cardinality within a fixed gcd class changes the answer.

This is a finite-field descent theorem for the ghost model, not a global absolute-shtuka construction.
