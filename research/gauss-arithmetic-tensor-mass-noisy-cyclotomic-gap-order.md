# Exact high-mass separation exponent of one-outlier orbit records

[Kaczynski's injectivity theorem](https://github.com/eliottcassidy2000/math/blob/60d2df1b017da20c4c55a87901a3ad42e170026c/research/arithmetic-tensor-one-outlier-cyclotomic-injectivity.md) separates every two distinct binary half-system masks at each integral one-outlier mass ≥3. The numerical question is different: how small can the closest two distinct records get as the mass grows?

Fix an odd clock N≥5 and let s be the *smallest divisor of N that is at least five*. Put t=mass−1. The smallest positive gap between the scalar costs of any two distinct binary masks on the nontrivial signed pairs is

    Theta_N(t^(−N/s))     as t→∞.

In particular the exponent is one for every odd prime, three at N=15 and 27, five at N=25, and nine at N=45. These are formal record comparison costs, not a claim about actual prime-gap data.

## From logarithms to a rational first Fourier difference

Let z=exp(2πi/N), and let c_j in {−1,0,1} be the difference of two masks, for j=1,…,(N−1)/2. Write C=sum c_j. The cost difference expands for t>1 as

    sum_(r≥1) [ (−1)^(r+1)/(r t^r) ] [ C − sum_j c_j cos(2πjr/N) ].

Make the symmetric integer tape B with B_0=2C and B_±j=−c_j. Its total is zero, and twice the bracket is its Fourier coefficient at r. A nonzero c has a nonzero Fourier coefficient. For any grouping of frequencies of the same order, those coefficients are conjugate, so either all vanish or none does. Frequencies of order d|N have smallest positive address N/d. Consequently the first nonzero Taylor order is N divided by the largest order supporting a nonzero Fourier coefficient.

We seek the largest attainable Taylor order. If it were greater than N/s, the only possible nonzero frequency order would be three (order one is absent since B has sum zero). Then B would be periodic with period three. Since that case requires 3|N and N>3, the equality B_0=B_3 forces the even number 2C into {−1,0,1}, hence B_0=0. The two other entries on the period are equal by reflection; zero sum forces both to vanish. This contradicts c≠0. Thus the order is at most N/s.

For attainment choose B periodic with period s: give residues ±1 value +1 and residues ±2 value −1, with all others zero. These are four distinct residues since s≥5 is odd. Then B_0=0, the total is zero and c_j=−B_j comes from two binary masks. All nonzero Fourier coefficients have addresses divisible by N/s, so the first nonzero one is at least N/s, and the upper argument forces equality. There are finitely many mask pairs at fixed N, each with a nonzero leading coefficient; taking their minimum yields the stated two-sided asymptotic bound. At N=3 the lone pair of masks has exponent one directly.

The mass-two cyclotomic equalities and the high-mass approximate ones thus use different invariants: the former depend on doubling cosets, the latter on the largest surviving character order and the special even entry at address zero. A short-order prime factor of 3 is not by itself enough to make a long high-mass near-collision.
