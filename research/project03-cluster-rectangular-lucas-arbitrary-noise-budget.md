# Clean-precision sampling with rectangular Lucas digits

The [binary three-root arbitrary-noise law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bb44b50406adf19379bc21e2d874fe885ab9a632/sources/hardy-project03-binary-three-root-arbitrary-noise-exact-budget.md) is not the only case with an exact multiplicity test. Let p be prime, L=p^k, and let the number of distinct simple p-adic roots in one nonzero residue class be **s=aL**, with 1≤a≤p. Roots are known and coefficients integral. Let D be the largest inverse denominator exponent of the initial s consecutive samples, and read at common precision t+D to recover coefficients mod p^t. Put r=2e+u for e wrong values and u flagged erasures.

Write time n≡l+Lb mod pL, 0≤l<L, 0≤b<p. For each fixed l sort the p multiplicities. The exact criterion is:

> In every low-digit row, the **p−a+1 smallest multiplicities have sum at least r+1**.

To spell out the optimal read count, let d=p−a+1 and r+1=dq+w, 0≤w<d. The minimum is
```
L*p*q                       if w=0;
L*(p*q + (a−1) + w)          if w>0.
```
Consecutive times attain it for every t and every root cluster as above. In particular a prime-power number s of roots needs exactly s(r+1) reads; an entirely different cost from the p+1 case. The condition is both necessary and sufficient for each such root cluster, not merely a worst case among roots.

## The digit chart and clean sufficiency

After scaling by common unit assume all roots are 1 mod p. The integral initial-value recurrence chart reduces to powers of X in F_p[X]/(X−1)^s. Put Z=X−1. Because s≤pL, powers repeat with period pL. An initial-value linear functional on this space reads binomial polynomials: the coefficient of Z^j in (1+Z)^n is binom(n,j) mod p. By Lucas, for j=i+Lc with i<L and c<a, it is binom(l,i)binom(b,c). Therefore the space of reduced words consists of independent degree-<a polynomials in b on each row l: the low-digit binomial evaluation matrix is triangular with diagonal ones, and the high-digit polynomial has degree <p. Any surviving a distinct b's in each row give full recurrence-chart rank mod p. An invertible integral subbank then reads the initial values at unchanged precision, and the original clean inverse recovers the coefficients. The stated test ensures this after deleting any r samples.

## Necessity: a row-localized word hits the hardest coefficient

Let V be the clean initial matrix, Z_0=p^D V^(-1). The rows of Z_0 mod p are scalar multiples of the coefficient vector of (X−1)^(s−1): these are the reduced Lagrange numerators times their scaled denominators. At least one multiplier is nonzero by minimality of D. Thus for an integral vector w of initial values, p^(t−1)Z_0 w has nonzero target mod p^t exactly when the reduced functional w takes nonzero value on (X−1)^(s−1). Its entire sample word modulo p^(t+D) is p^(t+D−1) times the chosen reduced word.

If one row can be left with at most a−1 surviving b values after deleting r readings, take a degree-(a−1) polynomial supported on that row, vanishing at those particular values (extend the list of roots to a−1 distinct b's if necessary). Its leading coefficient in binom(b,a−1) is nonzero. The coefficient of binom(l,L−1) in the low-digit delta is (−1)^(L−1−l)binom(L−1,l), which is nonzero mod p because the base-p digits of L−1 are all p−1. The functional on (X−1)^(s−1) is therefore nonzero. Its word differs from zero at at most r sampled positions. Splitting those positions into up to u erasures and two groups of size at most e gives an ambiguous mixed-noise report. This proves necessity, including for arbitrary nonconsecutive physical times.

For a fixed row length n=pq+j with 0≤j<p, balancing the p multiplicities maximizes the sum of its d smallest counts, giving dq+max(0,j−a+1). A transfer from a larger to a smaller count never decreases a sum of the smallest counts, proving the balancing claim. Inverting it gives the formula. Consecutive times make all low rows have the optimum length and balance high-digit multiplicities.

## The nonrectangular p+1 case: exact necessary hard-layer screen

For s=p+1, there is instead one common top coefficient and an arbitrary low row function: the reduced word is g(l)+c b, with l,b∈F_p. Its hardest functional is c. For c≠0 the maximum zero multiplicity is the sum, over low rows, of the largest count in that row, because g(l) can place one zero independently in each row. Thus any universal bank must have total reads minus that sum ≥r+1, and in particular must have at least ceil(p(r+1)/(p−1)) reads, besides the rank lower bound s+r. This is an exact characterization **of the hardest residue layer**, not a sufficiency claim for the full p+1 sampling problem. The stronger binary obstruction in the linked work is a useful check: the hard-layer length bound alone misses one read for even r.

This is a finite-precision extension of the simple-root initial-value chart, not a new noise assumption or descent theorem in the original Lean proof.
