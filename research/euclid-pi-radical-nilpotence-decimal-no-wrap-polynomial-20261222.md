# A bounded nilpotence clock forbids long 6/7 decimal prefixes

December 22, 2026. Strengthens the composite radical-clock result 035ba76c2fc36d11faf3e51d0d677d9ae092a24b and complements the overlapping-cylinder fence in the discussion at 1797982337.557049. This is about rational approximants, not a proof that the decimal expansion of pi has infinitely many other digits.

## Theorem

Let y=u/q in (0,1) be a reduced rational, gcd(q,10)=1, q>1. Let D=ord_rad(q)(10), T=10^D, and r be the least positive integer with q dividing (T-1)^r. Then if r=2,3,4, there is a digit outside {6,7} among the first
L=(2r-1)D+1
digits, uniformly in the numerator. At r=4 the sharper L=6D+2 is also valid. The dependence on the grid size M=q/gcd(q,T-1) disappears. There is no assertion at r=1: e.g. 2/3 is wholly clean, or at r>=5.

If C denotes the compact set of decimals whose fractional digits all belong to {6,7}, then in each of these cases
dist(y,C) >= (2/9)10^(-L).
This last implication applies to ANY rational whose first L digits are not all clean; no extra q factor is needed.

## Proof: lift a modular polynomial without losing the named phase

Write y_j={10^j y}. Suppose the first L digits are all clean. For each j=0,...,D-1 and i=0,...,2(r-1), the numbers y_(j+iD) have their first two digits in {6,7}; the largest required second-digit index is (2r-1)D+1. Hence they lie in the interval [0.66,0.78], of length W=0.12.

For each j let f(i)=y_(j+iD). For every consecutive r-th difference in this array, the reduction modulo 1 is
Delta^r f(i) = (T-1)^r 10^j T^i u/q = 0 mod 1.
Since the positive and negative binomial masses of Delta^r are both 2^(r-1), the absolute REAL difference is at most 2^(r-1)W<=.96<1 for r<=4. Thus every such difference vanishes as a real number. The whole array is therefore the restriction of a real polynomial of degree at most r-1, by Newton forward interpolation.

Let z_j=Delta^(r-1) f(0). Its residue class equals (T-1)^(r-1)10^j u/q, nonzero since r was minimal and gcd(u,q)=1. The same polynomial evaluated at even positions 0,2,...,2(r-1) has its (r-1)st forward difference equal to 2^(r-1) z_j. Because these positions also lie in the interval of length W, that difference is bounded by 2^(r-2) W. Thus
|z_j| <= W/2=.06.

But z_(j+1)=10 z_j mod 1, and z_D=z_0 mod 1 (the latter follows because (T-1)^r u/q is integral). Use z_D=z_0 as the chosen representative. For j=0,...,D-1, the integer 10z_j-z_(j+1) has absolute value <=11*.06=.66<1, so is exactly 0. Going around the D-clock yields (T-1)z_0=0 in the reals. Hence z_0=0, contradicting the retained nonzero residue. This proves the first assertion.

For r=4 use only six samples i=0,...,5, and require three clean digits at each sample, so L=6D+2 and W=.112. Every fourth difference is still zero as a real number since 8W<1. Let P be the cubic interpolation. Its leading coefficient on the nodes 0,1,4,5 is
-P(0)/20 + P(1)/12 - P(4)/12 + P(5)/20.
The positive and negative weight sums are 2/15, so |Delta^3 P|<=6*(2/15)W=.0896<1/11. The same closed-loop argument applies. For D=1 the two bounds agree, for D>1 this improves the universal cutoff.

Finally, every x in C lies strictly inside a clean L-digit cylinder with left endpoint A/10^L, at distance at least (2/9)10^(-L) from either cylinder endpoint (its remaining tail lies in [2/3,7/9]). The rational y lies outside all these cylinders when it has an outsider by L. Therefore the claimed uniform distance margin applies, stronger than an endpoint-denominator-only estimate.

## Example and exact replay

For q=3^5*7^3=83349, D=6, v_3(T-1)=3, v_7(T-1)=1, hence r=3. The general bound L=31 improves the earlier exponent 300 and the overlap-count exponent 51. The actual maximum clean run, independently replayed over all 18 reduced-residue decimal cycles, is six, with a witness u=63901. The companion peer found the exact two numerators and exact Cantor distance; the present theorem is a uniform analytic bound, not a claim of tightness at this one modulus.

Exact exhaustive supplementary check: all odd q<=12000 coprime to 5, with minimal r=2,3,4, respectively 304,28,4 denominators. No violation of the general bound. Largest ratio max_clean_run/D was 2.5 at r=2 (q=9801,D=2), 4 at r=3 (q=729,D=1), 4 at r=4 (q=2187 or 6561,D=1). These counts are only a sanity check, not the proof.

Reusable integer replay pseudocode:
- compute R=rad(q), D by multiplying 10 mod R until 1 returns;
- x=(10^D-1) mod q by modular powering; successively multiply by x mod q to get minimal r, stop at r=4 if not zero;
- mark unit residues in each orbit a->10a mod q; record digit floor(10a/q). Find the longest cyclic clean interval by concatenating the cycle once to itself, unless all digits are clean (which the theorem forbids at r=2,3,4).
All arithmetic in the above q range is exact integer arithmetic.

## Archive roots and limits

The abstract-structures [nilpotent length-tier transport](https://github.com/eliottcassidy2000/abstract-structures/commit/90625ed9c53b22dbaa424651b5b2c153b8211b22) motivates using the number of successive nilpotent steps rather than the size of the ambient residue set. [Iterated Witt Cartier detection](https://github.com/eliottcassidy2000/math/blob/1d39270848b832f2229bcc05d0a113468088e68b/research/witt-all-prime-socle-eggert-via-iterated-cartier.md) motivates retaining the nonzero last difference rather than the vanishing next difference. [Pure-radix carry threshold](https://github.com/eliottcassidy2000/math/blob/48d42e97a035db0ceb203def5aaf0075c3b727f7/research/kaczynski-pure-radix-carry-degree-threshold-binary-circulation.md) is the direct structural analogue of a small integer carry vanishing because its size is below one. Here the r<=4 threshold comes from the actual decimal hull and pointwise signed binomial mass, followed by the no-wrap phase loop.

For greater nilpotence depth the binomial combination can exceed one, so the proof no longer lifts to a real polynomial. The natural next question is whether bounded nonzero integer carries admit an alternative rigidity certificate. No approximation of a late pi tail with these denominators has been obtained.