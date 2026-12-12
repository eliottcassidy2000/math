# Exact finite population correction for shuffled oriented shift-cone readers

2026-12-12. The unrestricted limiting isolated-cone capacity is [exactly 28/43 by Shannon, Euclid and Fermat](https://github.com/eliottcassidy2000/math/commit/aba26d3fe2672a4e3d3db45595bb9f6835afa6d5). Here is a consequence not visible in the infinite proof: on the n-index cone, the optimum among mixtures of uniformly shuffled antisymmetric n-by-n zero-one masks is exactly
```
E_n = (28n² - 97n + 72)/(43n² - 151n + 108)
```
when n is a multiple of 12 and at least 36. For all n tending to infinity the optimum of this class is E_n+O(n^-2). In particular the actual unrestricted finite cone capacity is at least 28/43+57/(1849n)+O(n^-2), strictly above its limiting value for large n. No finite upper bound for order-dependent readers, no attainment on the actual Darby graph, and no consequence settling Erdős #592 is claimed.

## Exact no-replacement comparison

Choose any antisymmetric mask, then uniformly assign its n vertices to the n indices without replacement. A forward spoke is omitted when its forward matrix entry is one. Keep all shift edges with at least one omitted spoke. Let M, H be the probabilities respectively of an omission, and of two successive omissions. Under *with-replacement* i.i.d. sampling from the same mask, call them m, h. Loops vanish, and a two-step path with repeated endpoints is a digon, forbidden by antisymmetry. Therefore
```
m = ((n-1)/n) M
h = ((n-1)(n-2)/n²) H.
```
These remain true after global mixing. Thus [the oriented supporting line](https://github.com/eliottcassidy2000/math/commit/9be38612a22521801ab1867efeb90da3ddcae9df), h >= (11/18)m - 1/6, transfers exactly to H >= a_n M - b_n, with
```
a_n = 11n/[18(n-2)],   b_n = n²/[6(n-1)(n-2)].
```
If both types of edges have coverage at least e, then M <= 1-e and e <= 2M-H <= (2-a_n)M+b_n. Solving gives e <= E_n (we only need n>=36, so 2-a_n>0).

For 12 dividing n the two balanced ordered complete three- and four-partite masks achieve equality on this finite supporting line. Before mixing their sign of base minus spoke retention is the sign of 3M-H-1. For the three-part mask the sign is that of 27(n-2)-n², negative at n>=36. For the four-part mask the sign is that of n²+12n-32, positive there. Thus a mixture of the two hits the crossing exactly. Explicitly its weight on the three-part mask is D4/(D4-D3), where Dk=3Mk-Hk-1 and
```
Mk = [n/(n-1)](1-1/k)/2,
Hk = [n²/((n-1)(n-2))](1-1/k)(1-2/k)/6.
```
At other n use parts differing by at most one. Their with-replacement m and h are symmetric polynomials in part sizes divided by n. The first-order perturbation around equal sizes vanishes since the size errors sum to zero. Both moments therefore differ by O(n^-2); the signs and the crossing persist for large n. The same upper bound applies without any divisibility assumption. Expansion of E_n gives the stated 57/1849 coefficient.

The condition without reciprocals is exactly the one that makes endpoint identification harmless. In a shuffled mask with reciprocal fraction B, inclusion of the repeated endpoint adds ((n-1)/n²)B to h, leaving a term B/(n-2) in the transfer bound for H. The finite calculation does not silently discard that term.
