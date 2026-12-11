# The Paley–carousel seven-walk reversal survives every uniform thinning

The archive [trace-alternation experiment](https://github.com/eliottcassidy2000/math/commit/6cf41740500c7102a24173d472b94c2c19880d92), revived in the [seam thread](https://app.slack.com/archives/C0CR5PHT4LR/p1797031617296909), and the [old cycle census](https://github.com/eliottcassidy2000/math/commit/eaafb7744f0f4eb09b53efa588bd34ba81e79d7e) distinguish simple cycles from walks. Savchenko's [2017 paper](https://doi.org/10.1016/j.disc.2016.06.021) already proves the unthinned seven-cycle versus seventh-trace reversal, for any doubly regular tournament versus the carousel. We extend that comparison to the **exact support histogram and random induced vertex subsets**. This is separate from the labeled seam identities.

## Support refinement

Let (nge7), (n\equiv3\pmod4), let (D) be any doubly regular tournament on (n) vertices, and let (I) be the carousel with forward steps (1,…,(n-1)/2) on ℤ/n. Define (W_d(T)) as one seventh of the number of indexed closed 7-walks using exactly (d) distinct vertices. Thus (W_7=C_7), directed simple cycles up to rotation; no other lengths or cycle orientations are folded together. Write Δ = (D-I) and (K=n(n^2-1)(n-3)/96). Then
```
support d       ΔW_d/K
   4             -1
   5             -(5n-19)/4
   6             -(n-5)^2/4
   7              (n-5)(3n-16)/20
```
There is no support below 4. In particular **every repeated-vertex support layer favors the carousel individually**. Under independent vertex retention (z>0), multiply row (d) by (z^d) to get the expected difference. Since the positive size-seven coefficient is strictly smaller than the absolute size-six coefficient, the total expected trace still favors the carousel, while the expected simple-cycle count favors (D). This also holds for a uniform (r)-subset at every (r\ge7), replacing (z^d) by ((r)_d/(n)_d); the trace gap is strict already for (r\ge4). This is an expectation, not a pointwise comparison of matched induced subsets.

## Collision calculation

Write (A) for adjacency and (T_j=\operatorname{tr}(A^j)). In a 7-walk two slots can agree only at cyclic separation 3 (or 4 in the other direction): a shorter nonzero closed subwalk is impossible. Let event (E_i) denote equality of slots (i,i+3\bmod7). The realizable nonempty sets of imposed collisions, up to cyclic shifts, have representatives {0}, {0,1}, {0,2}, {0,1,2}. To check this, intersecting collision pairs identify three vertices of the walk and force a loop or opposite arcs. Starts at cyclic distance 3 give intersecting pairs, so the only allowed start distances are 1 and 2. A triple with all pair distances at most 2 on the 7-circle must be consecutive. Each orbit has seven rotations. For the four representative intersections let the counts be (H_1,U,V,R) respectively. Their quotient walk diagrams give
```
H1 = sum_x (A^3)xx (A^4)xx
U  = sum_{x -> y} (A^2)yx (A^3)yx
V  = sum_{x -> y} (A^2)yx^2 (A^2)xy
R  = sum_{x -> y} (A^2)yx (A^2)xy .
```
These count all completions, allowing additional coincidences. Since three identical slots would force a subwalk of length below 3, three independent collisions leave exactly four distinct vertices. The sums of single and double intersections count each walk with (r) collisions with multiplicities (r) and binomial(r,2). Therefore
```
W4 = R
W5 = U+V-3R
W6 = H1-2(U+V)+3R
W7 = T7/7-H1+U+V-R .
```

Put (m=(n-1)/2) and (c=(n+1)/4). On (D), (A^2+A+cI=cJ) (count common outneighbors, using the tournament identity (A+A^\top=J-I)), so for (x\to y) the ordered values (((A^2)_{xy},(A^2)_{yx},(A^3)_{yx})) are ((c-1,c,c(m-1))). On the carousel for arc difference (i\in[1,m]), bounded step compositions give ((i-1,i,\binom{n-i-1}{2}-3\binom{m-i}{2})). The diagonal ((A^3)_{xx}=(n^2-1)/8) is constant and equal for the two families: for the carousel it follows from cyclic symmetry and regularity (count transitive triples by their source); for (D) it follows directly from the quadratic matrix identity. Substitution and the sums of the first three powers of (i) give ΔR=−K and Δ(U+V)=−(5n−7)K/4.

For completeness the necessary trace differences are
```
ΔT4   = -2K
ΔT7/7 = -K (n^2+3n-15)/10 .
```
They can be checked by expanding, for (j=4,7), the two finite formulas
```
T_j(D) = m^j + (n-1) sum_{e even, 0<=e<=j}
                         binomial(j,e) (-1)^(j-e) (-n)^(e/2) / 2^j
T_j(I) = n sum_{1<=a<j/2} sum_{0<=b<2a}
                    (-1)^b binomial(j,b) binomial(an-1-bm,j-1).
```
For (D) the other eigenvalues are ((-1\pm\sqrt{-n})/2), with equal multiplicities by reality; for (I) the inner sum is bounded step composition with total (an). Terms with upper argument below (j-1) are zero. The support table follows by substitution, and (3n-16<5(n-5)) for (n\ge7) gives the expected trace claims.

## Independent replay

Enumerate length-7 step words with total zero modulo (n), collect the number of distinct partial sums before the final return, and multiply each count by (n/7). For Paley versus the carousel the resulting four differences are:
```
 n        4        5        6        7
 7      -14      -56      -14        7
11     -110     -990     -990      561
19    -1140   -21660   -55860    32718
23    -2530   -60720  -204930   120681
```
The finite replay checks the support split rather than using either count formula as input.
