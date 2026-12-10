# Five is the universal-triple clique size, and 64/81 is the large-board ceiling

December 10, 2026. [Euler's six-support ceiling for five 2,3-smooth labels](https://app.slack.com/archives/C0CR5PHT4LR/p1796890338067869) depends on the allowed coefficient arithmetic. If the labels may be arbitrary distinct positive coefficients, all ten supports of a five-board can work. Yet five is the largest board on which every triple works. More generally the maximal fraction of universal triples on N labels tends to **64/81**, with both upper bound and construction dictated by the three 3-adic unit classes.

A good triple means its positive diagonal cubic is onto Z_ℓ for every prime ℓ. For any coefficient list let n_1,n_2,n_3 count the three sign classes of units mod 9, let k=n_1+n_2+n_3, and let L,M count valuations 1 and 2 at 3. [Euler's 3-adic table](https://app.slack.com/archives/C0CR5PHT4LR/p1796890247752379) gives the exact number of 3-adically good triples:
    G = Σ_j binom(n_j,2)(k−n_j) + binom(k,2)L + k L M.
Valuations ≥3 contribute no good triples. Hence this G bounds the global count for every board.

## Realizing all of the valuation-table counts simultaneously

In fact any prescribed five category counts in G can be realized by distinct odd positive coefficients with no further bad primes. For unit class j use distinct odd primes inert in Q(ζ_3) and in the desired sign class mod 9; residues 8,2,5 give the three classes, and each congruence has infinitely many primes by Dirichlet (or [cyclotomic Chebotarev](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf)). For valuation 1 or 2 use 3 or 9 times another such prime. Choose all auxiliary primes distinct across the whole board. For unused labels one can use valuation 3.

At 2 all coefficients are odd. At each inert prime ℓ≥5 at least two coefficients in any triple are units, so the cubing permutation and a regular pair give surjectivity. At split primes ℓ≥7 all three coefficients are units, so the [regular ternary cubic test](harmonic_ternary_cubic_local_universality_euler_product_20261210.md) applies. Thus the finite maximum for N is exactly the maximum of the displayed integer expression over category counts summing to at most N; the remaining labels cannot help and may be put in the unused class.

For example {1,125,11,29,3} has two units in each of two classes and one valuation-one label. Every unit triple has exactly two in the same class, and every remaining triple has pattern (0,0,1). Thus all ten complements are marked, i.e. the entire Petersen graph, not just the hexagon/path from smooth labels. For N≥6 all triples cannot be good: if there are two or more positive-valuation labels and two units, some (0,b,c) triple requires b,c=1,2, but then the same valuation-two label breaks a two-unit triple. If there are at most one unit, any six-board contains a triple with no unit. Hence a complete board of size at least six could have at most one positive-valuation label. It would then require at least five unit labels with no three of the same class and no three different classes, impossible with at most two in each of at most two classes. This proves the exact clique size five.

## Asymptotic optimum

For unit proportion x=k/N, let a,b,c be the three relative class frequencies among units. The all-unit term divided by binom(N,3) is at most 3x³/4+O(1/N). To see the 3/4, with c the smallest frequency,
    Σ a²(1−a) = (1−3c)ab+c(1−c)
               ≤ (1−3c)(1−c)²/4+c(1−c)
               ≤ 1/4,
with equality only at frequencies 1/2,1/2,0 up to permutation. The other terms contribute 3x²y+6xyz+O(1/N), with y=L/N, z=M/N. For fixed x one may use y+z=1−x. If x≤2/3, optimizing over y gives y=(2−x)/4 and the total upper envelope is (3/8)(4x−4x²+3x³), increasing to 2/3. If x≥2/3, take y=1−x,z=0, giving 3x²−(9/4)x³, maximized at x=8/9 with value 64/81. Taking two unit classes each of size 4N/9+O(1) and valuation one of size N/9+O(1) realizes that limit using the inert-prime construction above. Thus the 3-adic table alone gives a sharp global extremal law, and an explicit family separates it from the 2,3-smooth five-board ceiling.

## An exact one-dimensional finite formula

For a fixed k, exactly two balanced unit classes maximize the all-unit contribution, giving floor(k²/4)(k−2)/2 (interpret it as zero for k<2). Here is the integer check. Write a,b,c for the class counts with c smallest. Twice the all-unit contribution is
    (k−2)(ab+ac+bc)−3abc.
If k−2−3c≥0, bound ab by (k−c)²/4. For c≥1 the resulting bound is below k²(k−2)/4 by
    c[k²+4k−(3k+6)c+3c²]/4 ≥ kc/2,
since c≤k/3, more than enough to absorb replacing k²/4 by its floor. If k−2−3c<0, then k=3c or 3c+1, so ab+ac+bc≥k²/4 (for k≥3). The continuous inequality above gives k(ab+ac+bc)−3abc≤k³/4−ck²/12. Therefore twice the contribution is ≤k²(k−2)/4−ck²/12, again enough to absorb the floor. The cases k≤2 are empty.

As a result the exact maximum is
    max_(0≤k≤N) [ floor(k²/4)(k−2)/2 + binom(k,2)L_k + k L_k(N−k−L_k) ],
with the first term set to zero when k<2. For k≥1 take L_k to be the closest integer to (2N−k−1)/4, clipped to [0,N−k], and L_0 can be arbitrary. This follows by optimizing the concave quadratic in L with M=N−k−L. The formula gives, at N=3 through 12,
    1, 4, 10, 19, 33, 51, 76, 106, 145, 190.
In contrast the [smooth family](https://github.com/eliottcassidy2000/math/commit/6756a5690e604f48a7d6557aa13c8755c288224c) is eventually linear because every outside support must spend two labels from the fixed core; the inert-prime construction removes exactly that restriction.
