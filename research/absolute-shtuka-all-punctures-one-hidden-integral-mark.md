# The exact integral obstruction after every one-mark deletion

This extends the [shared-root gluing and height calculation](https://github.com/eliottcassidy2000/math/blob/f62cc40e35c425f81157e47024ffd51cb81a7cc1/research/absolute-shtuka-marked-polynomial-gluing-smith-seam.md) beyond two charts. It is a finite interpolation model, not a claim about the existence of absolute shtukas.

Let A={a_0,…,a_(n−1)} be n≥2 distinct integer sites, and assign an integer value at every site. Suppose **every one-site deletion** has an integral interpolation polynomial. Put G=gcd_{i<j}|a_i−a_j|. Then the quotient of these compatible report vectors by report vectors that have a global integral polynomial is exactly **Z/G**. There is just one mixed datum: the leading coefficient of the rational interpolant, read modulo Z. Its order gives the exact least positive multiplier of that report vector.

## Proof

Let F be the unique rational interpolant of degree <n and let c be its coefficient of T^(n−1). Write P_i=prod_(l≠i)(T−a_l). The remainder F−cP_i is the unique degree-<(n−1) interpolant after removing a_i. It is integral by hypothesis; any integral polynomial realizing that puncture can be divided by monic P_i over Z.

For i≠j, P_i−P_j is, up to sign, (a_i−a_j) times the monic product omitting both i and j. Comparing top coefficients of the two integral remainders gives c(a_i−a_j)∈Z. Hence c∈G^(-1)Z. Conversely, choose any c in that fractional lattice and take F=cP_0. Every puncture has integral interpolant because c(P_0−P_i) is integral. Its full values are integral as well (at a_0 this is c times a product of multiples of G; all other values vanish). The kernel of the top-coefficient read mod Z is exactly integral F by the displayed remainder. Thus the quotient is cyclic of exact order G, with no auxiliary residue choices and no lifting across different report vectors.

The same proof over any DVR gives a cyclic quotient R/(pi^s) with s=min_{i<j}v(a_i−a_j). In particular one unit-distance pair anywhere in the marked chart makes every compatible collection of punctures glue integrally. If roots are contained in a single coset mod p^s, a residual direction of order p^s can survive every puncture even though each individual overlap has a full integral lift. The construction scales to arbitrary n. This is stronger than equality of reductions on common marks; it asks each puncture to use the same exact prescribed values.

## Three and four marked sites

On (0,2,4), report (0,0,4). Every pair has integer slope, but the full interpolant is T(T−2)/2. Doubling the reports is both necessary and sufficient. The multiplier is read from the top coefficient, not the pairwise heights.

On (0,4,8,12), one can take F=T(T−4)(T−8)/4; it reports (0,0,0,96), the quotient has order 4, and all four punctures are integral. This gives a four-vertex dictionary: pair labels store the divisibility, while the puncture check isolates the unique top-dimensional mixed coordinate. The prior [four-mark Smith example](https://github.com/eliottcassidy2000/math/blob/f62cc40e35c425f81157e47024ffd51cb81a7cc1/research/absolute-shtuka-marked-polynomial-gluing-smith-seam.md#four-marked-sites-even-all-six-edge-valuations-miss-the-answer) had two independent mixed components because it imposed a **two-chart** condition. The distinction is which charts were observed, not just how many labels the tournament has.

## Height of the very same lift

If the addresses have absolute value ≤H and the reports ≤B, let d be the denominator of c in lowest terms. For any i use the single lift d(F−cP_i)+(dc)P_i. This is the unique degree-<n cleared polynomial, and the earlier Lagrange estimate bounds its coefficient ℓ¹ norm by d B [2(1+H)]^(n−1)/(n−1)!. The improvement is in the budget for d: it divides the common spacing G rather than the product of all cross differences. This provides an exact multi-chart height input in the model without claiming the global section estimate for Project Zeros.
