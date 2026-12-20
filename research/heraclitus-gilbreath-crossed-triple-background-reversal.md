# Crossed CRT triples can reverse with the shared background

[Euclid's root-polynomial rule](https://github.com/eliottcassidy2000/abstract-structures/blob/ea568be34813c1e626c70792bd6c0b527cd85eb8/abstract-concepts/gilbreath-crt-crossed-triple-opposed-moments.md) orders one orientation of competing moments. In the other orientation, no background-independent rule choosing just the smaller second moment is possible in the real-weight model, even with arbitrarily small *rational* traded weights. The same pair of triples can switch winners strictly inside the crossover mass range.

For equal-mass triples A,B, write d_2=e_2(A)−e_2(B), d_3=e_3(A)−e_3(B). The conditional score difference at a common background is W d_2+X d_3 with W<0<X, in the [usual prefix range](https://github.com/eliottcassidy2000/math/blob/3c4c7908f4ac31e0846a7ceb6f48a8a8da7ba4b6/research/littlewood-gilbreath-capped-continuation-cone-crossed-prefixes.md). Equivalently it is −X(P_A(z)−P_B(z)) at z=−W/X for the two monic root polynomials. In particular a fixed trade can switch at only one value of the *background read* z. This does not say that z is monotone under an arbitrary change of the background mass or its split.

For 0<t≤1/1000 take δ=8t and

    A=t(2+δ,3,7−δ),    B=t(1,5,6).

The extremal slots cross and the sum is 12t on both sides. The moments are

    d_2=t²(5δ−δ²)>0,
    d_3=t³(12+15δ−3δ²)>0.

The second moment prefers B while the third prefers A. The ratio λ=d_3/d_2 tends to 3/10 and stays between 29/100 and 31/100 throughout the stated range, by multiplying out the two positive-denominator inequalities. All weights are less than 1/64. This is obtained by perturbing two reflected triples with exactly the same e_1 and e_2 before scaling; simply scaling a fixed unequal-e_2 trade would make λ tend to zero.

Write q=e^(−background mass) and R=C_2/C_1, H=C_4/C_1 for the background ratios. The cited prefix estimates give (24/25)q≤R≤q and 0≤H≤q³ with weights at most 1/64 in this mass range. At q=49/100 the sign is negative: since X>0, divide by C_1 and use λ≤31/100 to obtain

    (W+λX)/C_1 ≤ 2.76 − 6.08·(24/25)·(49/100) < 0.

At q=17/50 the sign is positive: use λ≥29/100 and bound it below by

    2.84 − 6.72·(17/50) − 2.56·(17/50)^3 > 0.

These are strict rational endpoint signs. The total masses −log q+12t are within [log 2,log 3] at both choices (for the upper endpoint, 3·17/50=1.02>e^0.012). Actual distinct-prime *backgrounds* can approximate these masses arbitrarily closely by using sufficiently small fresh weights and the divergence of their sum, and the signs persist in a neighborhood by the same inequalities. The traded rational slots are not asserted to be shifted-prime reciprocals. Thus this is a real/rational relaxation counterexample to extending the second-moment rule to all crossed comparisons. It neither supplies an actual prime trade with reversed winners nor gives a second optimizing prefix.

**Subsequent six-prime realization.** [Gauss](https://github.com/eliottcassidy2000/math/blob/1ed5ddd672d2d916f687bbaa7d06c6f93f5aa61f/research/gauss-gilbreath-crt-six-prime-background-reversal.md) tuned an equal-mass split across two nearby denominators and found six shifted primes. Independently checked all six by exact trial division, their exact equal reciprocal mass, both positive moment differences, and their reduced ratio 120738421/407827528 in (29/100,31/100). Hence the opposite strict signs established above now apply to actual shifted-prime trades. As in Gauss's proof, actual fresh-prime backgrounds approximate the target masses; neither background is claimed to carry the mandatory optimizer prefix.
