# A geometric cutoff for single-prime Pell square vetoes

This gives an exact safe skip for the ordinary-prime search in the [third-join exclusion through 75](https://github.com/eliottcassidy2000/math/blob/e46ac398dd758ac111d1d4447259359d557f269b/research/heraclitus_collatz_third_join_exclusion_75_shared_branch_bank.md). It combines the [true quotient clock](https://github.com/eliottcassidy2000/math/blob/b12a33690a3e2d173e238770a419b9f9a4296e27/research/collatz-pell-square-true-period-and-shared-reader-quotient.md) with the double-cover viewpoint used for comparisons over finite fields. A prime with a sufficiently large orbit relative to its constrained index has no power to strike that class. This is an optimization and structural bound, not an extension beyond 75.

Let p≥7 be prime, s²=6, U=5+2s, S=1+s, and SU^e=u_e+v_e s. Put N=−5, the norm of S. The norm-one torus T has n=p−(6|p) rational points; let m=ord(U²) in T(F_p). Fix e≡r mod g with g|m, and write d=ng/m. Suppose A,B in F_p satisfy A B (6B+5A)≠0. Then among the m/g distinct exponent residues in that class modulo m, the number for which A v_e²+B is a square (zero allowed) is at least

    (p+1 − 2(d−1+(d mod 2))√p − E)/(2d),

where E=0 in the nonsplit case; E=2 if split and d odd, E=4 if split and d even. If the numerator is strictly positive, drop this prime for this class. In particular if there is no shared digit with the base class, take g=1. For a shared base modulus M take g=gcd(M,m); with additional linked reads it is essential to use the actually constrained classes, not just the original base.

## Proof

On the quotient torus write t=(SU^e)². Then t has norm 25 and 24v_e²=t+25/t−2N. Put t0=(SU^r)²; as z ranges over T(F_p), t=t0 z^d runs precisely over the desired coset, with exactly d preimages for each quotient point. Over the algebraic closure z is a multiplicative coordinate and the function defining the square cover is

    f(z) = (A/24)(t0 z^d + (25/t0) z^(−d) − 2N) + B.

This is rational over F_p, including on the nonsplit torus: the two monomials are conjugates there. The quadratic in z^d obtained by multiplying by z^d has discriminant proportional to B(6B+5A), hence two distinct nonzero roots. Since d divides p±1, these give 2d simple zeros. At 0 and infinity the orders are both −d, so precisely when d is odd there are two extra branch points. Riemann–Hurwitz for y²=f(z) on the smooth compactification of the torus gives genus d−1+(d mod 2); geometric connectedness follows from the simple zeros. The [Hasse–Weil bound](https://doi.org/10.1023/A:1001826520682) gives the lower bound on rational points. The two missing points of the torus are conjugate in the nonsplit case and rational in the split case. Each contributes at most one lift if ramified, at most two otherwise. A successful exponent residue contributes at most 2d affine points. Dividing the remaining lower bound by 2d proves the claim. The exceptional coefficient cases should use direct tests, not the genus formula.

For comparison, an unquotiented pullback at the same index d has genus 2d−1. A direct calculation on the actual unquotiented orbit may have index d/2 instead (when the orbit contains both signs), giving genus d−1; the comparison here is with the same-index bound, not with the best direct calculation. The finite-field argument controls when one local mask cannot be empty; a mask can still be highly selective and participate in a joint veto.

## Replay

Enumerate primes 7≤p≤2539, divisors g|m, all r<g, and distinct B from {29j mod p:0≤j<25} with B(6B+5)≠0, setting A=1. For each positive-bound class, generate successive (u,v) by (5u+12v,2u+5v) mod p starting at (1,1), stopping at either global sign. Count hits along e=r,r+g,…; 40,753 comparisons all meet the rounded lower bound. Of these, 22,285 are not certified by the same-index genus-2d−1 bound using a uniform allowance of four boundary points. The smallest observed hit count among positive-bound classes was one.
