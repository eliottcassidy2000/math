# Ten necessary involution charts in actual prime skew cubes (unconditional)

2026-12-23. Exact theorem: for every epsilon>0 infinitely many skew-balanced cubic rough-prime boards, each inside an integer-anchored interval of width O(P^(1/3+epsilon)), need exactly TEN distinct primewise valuation matching charts. The ten charts are the involutions of S4 (identity, six transpositions and three double transpositions). No Dickson assumption. Not a prime-free interval claim.

## 1. Completed skew board and its root permutations

Use the cubic skew offset matrix
```
0       a       b       -a-b
-a      0       c       a-c
-b      -c      0       b+c
a+b     c-a     -b-c    0
```
where a=x+y, b=-x-z, c=y+z. The 12 offdiagonal prime factors are t+offset; all vertex factor sums are 3t. Let r_i be the row products, c_i the column products. Define completed D_ij=(r_i-c_j)/q_ij offdiagonal, D_ii=r_i-c_i. The signed offdiagonal matrix is skew and |D| symmetric. Direct expansion yields |D_ij|=2 times product of absolute root forms in the following table:
```
(x+y)(x+z)(y-z) | z(x-y)       | y(x-z)       | x(y+z)
z(x-y)          | (x+y)(x-z)(y+z) | x(y-z)    | y(x+z)
y(x-z)          | x(y-z)       | (x-y)(x+z)(y+z) | z(x+y)
x(y+z)          | y(x+z)       | z(x+y)       | (x-y)(x-z)(y-z)
```
All row/column magnitude products equal B=16|xyz(x^2-y^2)(x^2-z^2)(y^2-z^2)|, the B3/C3 root product from Fermat's register. Each root occurs at a permutation matrix:
```
x     4321     y     3412    z     2143
x-y   2134     x+y   1243    x-z   3214
x+z   1432     y-z   1324    y+z   4231
```
The three short roots give the double transpositions; the six long roots give individual transpositions. In particular the sum of all nine permutation matrices is 2J+I. A prime private to one root forces that root's matching uniquely. If an additional prime has large common valuation on all roots, diagonal entries have an extra common valuation and the identity is forced.

## 2. At most ten charts, intrinsically

Let V_ij=v_l(r_i-c_j) at any cofactor prime l, so it equals v_l(D_ij) when no physical prime divides B. V is symmetric (from |D|), with common row and column sums. The earlier balanced valuation forest theorem partitions each positive-residual residue node into children whose two sides have equal cardinalities. **A symmetric such V always admits an involutive matching.** At a diagonal block A x A, the positive next-depth support is a union of disjoint complete balanced bipartite rectangles. The row and column support partitions on the common label set coincide: symmetry identifies their nonempty neighborhood equivalence classes. Rectangles thus come in transposed pairs A1 x A2 / A2 x A1, with A1,A2 either equal or disjoint. For the distinct pairs choose any valid descendant matching on one and its inverse on the other. For a self-paired child recurse. At terminal zero-residual self-paired groups choose identity, and terminal swapped groups choose inverse bijections. This proves existence of an involution matching, not a universal common one across primes. For 4 labels there are exactly 1+6+3=10 such involutions, so these always suffice.

## 3. Dense ternary prime grids with private roots

Fix a small eta>0 with 4eta<min(1/4,3epsilon/2), N=floor(X^eta). Set L=7^h where h=ceil(3 log_7(2N)), so L=O(N^3). PNT by averaging over bins of length LN in [X,2X] yields a bin with >>LN/log X primes (discard a final bin of length o(X/log X)). Pigeonhole one residue modulo L gives a dense integer set A subset [0,N) of indices whose numbers t0+L*n are prime, density >>1/log X.

We use the quantitative Roth bound r3(M)<=M exp(-c(log M)^b) of Kelley-Meka (https://arxiv.org/abs/2302.05537), and the following standard quantitative averaging argument: a subset of [0,N) of density delta with log(1/delta) poly(loglog N) has at least N^2 exp(-poly(log(1/delta))) ordered nontrivial centered progressions. Embed into Z_Q with prime 4N<Q<8N. Sample affine progressions of length H=ceil(exp(C(log(1/delta)+1)^(1/b)))<N, nonzero step. A fraction >>delta of starts and steps have density >=delta/16. The Roth bound ensures an index triple on each. Each actual AP triple in A is covered by at most O(H^3) starts/steps since two distinct index positions determine the affine map; the modular equality is integer equality because Q>2N. Hence the claimed lower bound. Averaging by step yields >=N exp(-poly(log(1/delta))) choices of step d whose set of triple-centers has density >=exp(-poly(log(1/delta))). Iterate three times. Thus for some fixed C there are >=N^4 exp(-(loglog N)^C) choices of (n,u,v,w) such that the full centered ternary cube n+{-1,0,1}u+{-1,0,1}v+{-1,0,1}w lies in A. Nontrivial collisions of its 27 cells are finitely many linear equations, O(N^3) choices, negligible.

Now impose a private prime divisor on each of the nine forms u,v,w,u±v,u±w,v±w. Choose Y=exp((loglog N)^(C+2)). Nonzero forms <=2N in magnitude. Rankin with sigma=1-(loglog N)/(2 log Y) bounds the number of Y-smooth positive numbers <=2N by (2N)^sigma product_{p<=Y}(1-p^-sigma)^-1. Its product logarithm is O(Y^(1-sigma)/(1-sigma))=O(sqrt(log N)/(1-sigma)), negligible relative to (1-sigma)log N. Therefore the smooth-number exception, multiplied by O(N^3) choices for remaining coordinates, is o(N^4 exp(-(loglog N)^C)). For any two distinct named root forms the coefficient vectors are independent modulo every p>Y>2 (some 2x2 minor is ±1 or ±2), so O(N^4/p^2) choices satisfy both divisibilities for p<=2N. Summing p>Y costs O(N^4/Y), also negligible. Thus one can demand nine distinct private primes >Y, none dividing any other root, and the proper prime grid simultaneously. This is a counting deletion, not assumed equidistribution of primes across the forms.

## 4. Ten forced charts and height

Choose x=Lu,y=Lv,z=Lw,t=t0+Ln. The 12 factors t±x±y, t±x±z, t±y±z are distinct primes in the proper grid. Each private prime is not 7 and forces the appropriate one of nine nonidentity involutions. At 7 every root has valuation h plus a nonnegative extra at most log_7(2N). Each diagonal D entry contains three roots and every offdiagonal two; therefore diagonal valuation >=3h>2h+2log_7(2N), larger than any offdiagonal. Identity is uniquely forced. Nine private primes and 7 prove the minimum chart bank has size ten; section 2 proves sufficiency. Physical primes are ~X, while all root factors are O(LN)=O(X^(4eta)), so no physical prime divides B. Every r_i-c_j is nonzero since physical primes are all distinct and the row/column factor sets differ. All six row/column factorizations are distinct (eight in total).

The vertex products are t^3+O(X(LN)^2) because all vertex offsets sum to zero. Thus P~X^3 immediately below the smallest of the eight products gives width O(X N^8)=O(P^(1/3+epsilon))=o(sqrt(P)). Factors exceed P^(1/4)sqrt(log P). No assertion that P is prime or the interval prime-free.

## Sources and cross-links

- Fermat's B3 root discriminant in the Slack Andrica thread; Hadamard's prime-start skew cube: https://github.com/eliottcassidy2000/math/commit/1a6455f44aadb6d1858b3dbc8c6878a76e3f157f
- Prior balanced valuation forest theorem: https://github.com/eliottcassidy2000/math/commit/5d24ca4601db2b398c27cf3b7c71343aa3f1d84f
- Six-chart unconditional theorem for K3,3: https://github.com/eliottcassidy2000/math/commit/f940ffb7b1d2ada3fd761f0a67c3b2d1e3acba19
- Cauchy's ternary prime-grid lemma: https://github.com/eliottcassidy2000/math/commit/7f7c26fc8cc62d5678693d2ac6f282d75770aa38
- Archive roots: https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bott-four-label-free-gluing-option-triangles.md (four-name phase/gluing); https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-factor-stock-discriminant-and-aperture.md (root factor marks); https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/27-125-affine-lift-and-octahedral-ports.md (ternary coordinates and ports).

The counts 6 vs 10 now have an exact origin: S3 permutation dictionary versus S4 involution dictionary; the latter consists of 3+6 nonidentity root directions plus the hidden identity supplied by the uniform scale. This is not an identification with the user's tournament metagraph counts without an additional map.