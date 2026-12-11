# Infinitely many Orevkov leading polynomials have full symmetric Galois group

December 11, 2026. This is a statement about the leading hypergeometric polynomial, not about solvability of the higher Orevkov rows or the planar Jacobian conjecture.

Let n=3e+1, m=(n−1)/2, and F(z)=₂F₁(−m,b;c;z), with b=−m−1/2 and c=(3−8e)/6. Take e=12a+4 with n prime. Let n lie in a ternary band 8·3^(j−2) ≤ n < 3^j. Suppose there is a prime h with 11e/20<h<3e/5 and q=8e+3−6h also prime. For e≥76 these conditions imply Gal(F/Q)=S_m. There are infinitely many such e, with ≫ 3^j/j² distinct choices in each sufficiently large band. Examples are e=76,220,664,676,1960; the first has (n,h,q)=(229,43,353) and group S_114.

## Two simultaneous tame seams supply a long prime cycle

The range on h gives 4e<q<5e. All factors in (−m)_r(b)_r/r! are q-units. In (c)_r the only multiple of q is the term at index h−1: its numerator scaled by 6 is −q. Indeed the range of all these scaled factors is (−2q,q), and they are of step 6. Consequently the coefficients of F at zero have valuation 0 before index h and −1 afterward.

At 1 the exact shifted coefficient is
    [x^r]F(1+x) = (−m)_r(b)_r(c−b)_(m−r)/(r!(c)_m).
The progression 6(c−b+s)=e+6+6s is even, so its only possible multiple of q is 2q. It occurs: q≡5 mod 6, so 2q≡4≡e+6 mod 6, and it lies between e+6 and 10e. It first appears at index m−k, where k=2h−e. The shifted coefficients thus have valuation 0 for r<k and −1 for r≥k. Both h and k are positive and less than q.

The Newton edges give a root block of width h near 0 and one of width k near 1, with respective valuations 1/h and 1/k in the local coordinates. The rescalings by q^(1/h) and q^(1/k) reduce to squarefree binomials with nonzero constant term. All remaining roots lie in the residual polynomial of qF away from 0 and 1: those two points have multiplicities exactly h and k by the coefficient calculations. No other residual root is repeated, by the Gauss differential equation (a hypothetical multiplicity between 2 and m<q has a nonzero leading second derivative at a point away from 0 and 1). Therefore over a sufficiently large unramified extension the local splitting field lies in the tame extension obtained by adjoining q^(1/lcm(h,k)). A generator of tame inertia acts as disjoint cycles of lengths h and k, fixing the remaining roots. Since h is prime and 0<k<h, its kth power is a pure h-cycle. The original one-seam interval q>5e did not reach h>m/3; the second seam is what makes that inequality available.

## A giant odd ternary orbit rules out the last block system

The prime n≡13 mod 36 gives a single-edge shifted n-adic polygon by the [prime-power hull theorem](https://github.com/eliottcassidy2000/math/blob/2baa657f351ead2a75adf9df8946a955f6ef0456/05-knowledge/results/hadamard_orevkov_prime_power_shifted_hull_exact_20261211.md). It supplies transitivity and a tame inertia m-cycle. Since m is even, that cycle is odd.

For the reciprocal polynomial at 3 put w=3^(j−1), u=w/3, and write n=8u+b with 0≤b<u in the stated ternary band. The 3-adic valuation at index t is t+v₃(n!)−v₃((n−2t)!)-v₃(t!). At slope (3w−1)/(2w) the support objective, after scaling by 2w, is
    t+w[s₃(n−2t)+s₃(t)−s₃(n)],
where s₃ is ternary digit sum. For any x≤(n−2w)/2 the indices x and x+w have equal objective, because the high ternary digit changes from 2 to 0 in n−2x and from 0 to 1 in x.

An unpaired index x<w lies above (n−2w)/2. Write x=au+b' with 0≤b'<u, a=1 or 2. Put C=floor((b−2b')/u), so C is −2, −1 or 0. Replacing x by b' replaces the high contribution s₃(8+C−2a)+a by s₃(8+C). For a=1 only C=−2,−1 are possible because x is unpaired; for a=2 all three are possible. Checking these five small cases, the replacement never raises this contribution and strictly lowers the index. Therefore the minimum lies on a paired x. The objective is congruent to the index mod w, so exactly one such pair minimizes it. The edge thus has width w and reduced slope denominator w, an irreducible local orbit of odd size w>m/2.

In the transitive global action, a nontrivial block system must put the support of the prime h-cycle inside one block. Otherwise a moved block belongs to an orbit of h blocks and would move more than h points. Since h>m/3, the only possible system has two blocks of size m/2. The giant odd 3-adic orbit cannot fit in one block, and it cannot meet both blocks (a transitive image on two blocks would have equal fibers). The global action is therefore primitive. Jordan's prime-cycle theorem gives A_m, since h≤m−3, and the odd m-cycle gives S_m.

## Infinitely many parameters without a prime-pair conjecture

Use the [finite-complexity linear-equations theorem for primes](https://annals.math.princeton.edu/2010/171-3/p08) on the three affine-linear forms in two variables
    36a+13, h, 96a+35−6h.
No two linear parts are proportional, and this system has complexity one. Modulo 2 and modulo 3 the first and third forms are already nonzero; choose h nonzero. At any prime ℓ≥5 the excluded three lines cover at most 3ℓ out of ℓ² points, leaving a good pair. In the scaled convex region set by the ternary band and 11e/20<h<3e/5, all three forms are positive and comparable to 3^j and the area is a positive constant times 3^(2j). The theorem gives ≫3^(2j)/j³ prime triples. There are O(3^j/j) possible prime h for any one a, so this yields ≫3^j/j² distinct e. No assertion that a prescribed e has both auxiliary primes is needed.

The companion replay checks the giant edge directly over small bands and both tame coefficient thresholds in explicit cases.
