# Fano birthday renewal: global uniform minimum on every two-level bias, and exact line ordering

2026-12-23. Extends [four-color exact biased renewal](https://github.com/eliottcassidy2000/math/commit/84e99fedd48aa3adb2cae131ae8e4b6107d0b62e) and [all binary palette local Hessian](https://github.com/eliottcassidy2000/math/commit/2727131b4ec2e2e15719dc303a9639e46dfaea94), together with the peer's Fano-specific cubic coefficient. Here the result is global on entire closed probability slices rather than a Taylor expansion.

Consider the random walk on F_2^3 with iid nonzero increments of probabilities p_i, i=1,...,7 (binary vector labels). Greedy repeat-interval covering starts each new scan with a distinct adjacent pair, normalized to (0,a). Read subsequent increments until the first repeated vertex. The last increment b is the next scan state. J is the number of new increments through the repeat, between 1 and 7. Let rho(p) be the renewal rate 1/mean stationary J.

**Theorem.** Among all p with at most TWO distinct coordinate probabilities, rho has a unique global minimum at uniform, rho_0=117649/355081. This includes every possible labeling and zero-probability endpoint. Moreover take exactly three coordinates of probability (1+4t)/7 and the other four (1-3t)/7, -1/4<=t<=1/3. Then the rate of the line assignment minus that of the independent-triple assignment has the sign of t^3 (strict except t=0). So the marked Fano assignment matters throughout this entire slice, not merely near uniform. No global result for three or more probability levels is claimed.

## Symmetry reduction

The smaller class has cardinality 1,2 or 3, possibly with lower rather than higher probability. GL(3,2) is transitive on singletons and pairs, and has two triple orbits (line, independent). With k in {1,2,3}, its probability is (1+(7-k)t)/7 and that of the complement (1-kt)/7, -1/(7-k)<=t<=1/k. The following classes are orbits of the corresponding stabilizers; list representative classes and slope d per class:

    point:       {1}, {2,3,4,5,6,7};       6,-1
    pair:        {1,2}, {3}, {4,5,6,7};   5,-2,-2
    line triple: {1,2,3}, {4,5,6,7};      4,-3
    basis triple:{1,2,4}, {3,5,6}, {7};    4,-3,-3

The pair stabilizer fixes its sum and is transitive on the affine complement of its span. For a basis triple, coordinate permutations give the displayed weight-one, weight-two and weight-three classes. The Markov chain on successive scan states lumps exactly into these two or three classes.

## Exact finite symbolic compiler

For a representative a of each class, enumerate all first-repeat paths starting from 0,a. On selecting next increment b multiply the running polynomial by (1+d_b t). At a terminal path of length J, add its polynomial multiplied by 7^(7-J) to K_(class(a),class(b)) and J times that value to U_class(a). Thus K/7^7 is the transition matrix and U/7^7 the vector of conditional mean increments. Every representative enumerates 11,743 terminal paths, independently giving the peer's 82,201 full-state total.

Use unnormalized stationary weights pi_i. For two states take pi=(K_10,K_01). For three states, with {i,j,k}={0,1,2}, take

    pi_i=K_ji K_ki + K_ji K_kj + K_jk K_ki.

These are the two-/three-state directed tree formula, or direct substitution in the stationary equation. Let N(t)=sum pi_i U_i, Q(t)=7^7 sum pi_i. Then mean J=N/Q, hence rho=Q/N. The denominator is positive even at the support endpoints: from any start a, an active increment b!=a can be the terminal increment by taking it twice (new site then repeat), so K_ab>=7^7 p_b^2; b=a repeats immediately. All active states form a single recurrent class, reached from any inactive state. There is a positive spanning-tree weight toward that class. The mean J is at least one.

At uniform N(0)/Q(0)=355081/117649. The primitive integer polynomials R=(N(0)Q-Q(0)N)/t^2 (divide the numerator by the common positive gcd of coefficients before removing t^2) are the following, coefficients in increasing degree:
123|4567: [1627788934,2675907771,2899341135,2375934805,708843420,-1295601180,-1933785396,-59003424,184188492,59191884,6333552]
1|234567: [3255577868,633341745,-1740818823,-172548696,417323696,-43452956,-49748280,23320208,6848000,-1579808,-459840]
124|356|7: [1431777101723456,-106298530001220,-1322224854524864,429082509737251,516086707607869,-389886135984321,459508559111748,-168296026766959,-82925573737864,281179215287908,-105962181889848,-67488376102116,-4908159403324,-16723572835568,-2002715231968,1373519493996,284631575472]
12|3|4567: [894860688577160,203499688324922,-186686445946016,648319271620767,400164562212500,-627370431597387,-361518700888980,318844872079440,-121912338968376,-108441909082080,4424508794528,-7569429467840,-37123442816512,-21727551708160,5185911950336,-2077133206528,-1619147991040]

Therefore strict positivity of each R on its entire interval proves the global minimum. For the line-versus-basis comparison, write T=(Q_line N_basis-Q_basis N_line)/t^3, again remove the positive integer content. Its increasing coefficients are:
[1014137911081491472,1495309033361175328,793083724938761984,-664037925329168796,-2614899963777040317,-3132982487067548171,-978271393433766005,2181945594966034640,1862289563427377521,-217717732541729560,-1099580274314233264,-930799105479192712,-96487946458432368,27217071774629044,-493340697475123200,-242837167040859232,202120677060703884,271472775438522000,152957194932444672,31770016579836864,-10206620640948816,-5980343464457856,-784614926861568]

### Exact Bernstein sign certificate

For any listed coefficient vector a of degree n and rational interval [l,h], choose common positive denominator M for l,h, and write t=(A+B x)/M, x in [0,1], A=Ml, B=M(h-l). Define

    p_k = sum_(j>=k) a_j binom(j,k) A^(j-k) B^k M^(n-j)
    b_i = sum_(k<=i) p_k binom(i,k) n! / binom(n,k)

Then b_i are the degree-n Bernstein coefficients of n! M^n R((A+B x)/M), or the corresponding expression for T. All operations are integers. This transforms the whole compact interval, including the endpoints, not a grid sample.

Every b_i is strictly positive. The minimum scaled coefficients (using M=product of the two endpoint denominators, as above) are:
- point, n=10, [-1/6,1]: 510765766584292225843200
- pair, n=16, [-1/5,1/2]: 176236903671737907644592107198349312000000000
- line, n=10, [-1/4,1/3]: 248606911707520058464665600
- basis, n=16, [-1/4,1/3]: 4915217953144604671485772535070470606684160000
- comparison T, n=22, [-1/4,1/3]: 429866869948869286475094269038123813066087913819899774894080000

Since Bernstein basis polynomials are nonnegative and sum to one, R,T>0 everywhere on their intervals. Comparing Q/N thus proves both claims, using positivity of all denominators.

## Reproduction pseudocode (NaN