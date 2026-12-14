# A squarefree obstruction to support-only Fermat small sections

2026-12-14 · Shannon. This follows the [transverse jet calculation](shannon_absolute_fermat_transverse_jet_and_frobenius_obstruction_20261212.md), [full-depth obstruction](shannon_absolute_fermat_all_character_nonvanishing_power_gap_20261212.md), and [ordered Frobenius history](shannon_absolute_fermat_ordered_history_genus_cost_20261213.md). Truncating the valuation threshold to prime support alone does not fix the determinant argument: there is a positive-density test family without a single deep finite-place contact. The entire fiber vanishing flag can be priced, with bounds uniform in the section degree.

## Setup and positive density

Fix a prime ell >= 5 and the Fermat curve C: U^ell+V^ell=W^ell. Set (a,b,c)=(k,k+1,2k+1), k>=1, k=1 mod ell, and keep only k for which abc is squarefree. The three entries are pairwise coprime and ell does not divide abc. The density among all positive k is exactly
```
(1/(2 ell)) product_(p odd, p != ell) (1-3/p^2) > 0.
```
Modulo 4 two of the four classes are allowed; at each odd p other than ell there are three distinct bad classes modulo p^2. The finite products follow from CRT. For p>Y, k<=X, the union of excluded classes has size O(X/Y+sqrt(X)) because p<=sqrt(2X+1) and every prime has at most three bad classes. This justifies the infinite product. For example, ell=5 gives 14,248 allowed k up to 250,000 by direct square-divisor sieve.

Let V_d be the integral homogeneous sections in degree d. At p|abc, impose Gauss valuation at least m on every cusp disk in the one bank met by the fiber over x=a/c, using radius p^(-1/ell). At other primes keep V_(ell m) integral. Denote the resulting Z-lattice by L_m; L_0=Z. This rule uses just prime support and the bank label. The radius can be interpreted by real-valued Gauss weights or after tame base change. These disks contain every geometric point of the checked fiber at their respective primes. Use the archimedean sup norm of |f|/max(|U|,|V|,|W|)^(ell m).

## Exact first nonvanishing minimum

Every section in L_m that is nonzero on the geometric fiber has sup norm at least (ab)^m, and (ab W^ell)^m attains it.

To see the lower bound, on W=1 write the fiber reduction in the basis U^i V^j, 0<=i,j<ell, and take any nonzero coefficient alpha in Q. At a tame prime the character contribution alpha u^i v^j is an ell^2-point Fourier average of section values at the fiber. Since p != ell, its absolute value is at most M_p^(ell m) p^(-m 1_{p|abc}), with M_p=max(1,|x|_p^(1/ell),|1-x|_p^(1/ell)). At p=ell, c is a unit, and reducing an integral representative by the monic relations U^ell=x, V^ell=1-x gives integral coefficients. Thus the same bound holds at ell without even a Fourier-denominator loss. At infinity the modulus of the character contribution is at most the sup norm, since 0<x<1 and M_infty=1. The product of all the absolute values of alpha u^i v^j is one by the rational product formulas for alpha, x, and 1-x. The product of M_p^(ell m) is c^m. It follows that the norm is at least (abc)^m/c^m=(ab)^m. The indicated extremizer pays the a and b valuation through its coefficient and the c valuation through W.

## Every later vanishing grade

Write F=cU^ell-aW^ell=bU^ell-aV^ell. For 0<=j<=m,
```
L_m intersect F^j (V_(ell(m-j)) tensor Q) = F^j L_(m-j).
```
Indeed F is primitive modulo every prime as a section, so division by F^j in the rational section space preserves integrality. This follows by clearing the least possible p-denominator and using injectivity of multiplication by the nonzero reduction of F on the integral special fiber. The Fermat special fiber at ell is nonreduced, so at that prime use instead that F mod ell is not divisible by its unique linear factor U+V-W: restriction to that line is c U^ell-a(U+V)^ell in characteristic ell, a nonzero polynomial. Thus F remains a nonzerodivisor there. At each marked tame prime the exact Gauss valuation of F in the local frame is 1, by the two-term expansion in the bank coordinate, and Gauss valuation is multiplicative. This proves the claimed flag identity.

If f is in the j-th step and not the next, write f=F^j g. The first-grade proof bounds the contribution of a nonzero fiber character of g from below by (ab)^(m-j) at infinity, without reference to the sup norm of g. On the complex disk |z-x|<x in the base z=U^ell/W^ell, all branches of U,V exist in the frame W=1; on every smaller concentric circle max(1,|U|,|V|)=1. On that circle F=c(z-x). Cauchy's estimate for g on each branch at the center, then the Fourier average and the limit of the radii up to x, show
```
a^j (ab)^(m-j) <= min norm in exact grade j <= c^j (ab)^(m-j).
```
The upper bound uses F^j (ab W^ell)^(m-j) and |F|<=c max(|U|,|V|,|W|)^ell. The constants are explicit for growing m and j. At fixed m,j the exact grade therefore has archimedean scale c^(2m-j). Grade zero has the exact minimum above.

## Exact determinant and forced vanishing

Set g_C=(ell-1)(ell-2)/2 and B(d)=rank V_d. At each marked prime the transverse formula from the earlier checkpoint gives
```
L = sum_(s=0)^(m-1) [B(ell m)-B(ell s)]
  = ell^2 m(m+1)/2 - g_C.
B(ell m) = ell^2 m+1-g_C.
```
The s=0 summand uses B(0)=1 rather than the Hilbert polynomial. With a fixed integral basis, the exact determinant radius is (abc)^(L/B(ell m)); its exponent in c is
```
delta_m = 3L/B(ell m) = (3/2)m + O_ell(1).
```
Thus for fixed m, on the positive-density family as k grows, *every* section bounded by any fixed multiple of that radius vanishes to order at least max(0,ceil(2m-delta_m)) along the entire geometric fiber. If 2m-j<delta_m the explicit upper-bound section in grade j lies below that radius eventually. No assertion about the constant at an exponent tie is needed. At ell=5, m=50, the determinant exponent is about 76.793: every section at this scale vanishes at least 24 times, and grade 24 occurs strictly below the scale for large k.

The implications are scoped to this scalar support-only norm and its determinant-scale small sections, not to all possible support-based estimates. On this family the exact large-contact recorder contains nothing extra: every contact has valuation one. The next comparison therefore has to change what controls nonvanishing, not merely reconstruct deep contact multiplicities beside the same determinant. In particular, these results do not construct an absolute shtuka or prove an effective arithmetic height bound.

## Source lead

[Scholze's December 8 MPIM lecture listing](https://www.mpim-bonn.mpg.de/node/23573/) and [Gestalten notes](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf) are separate from the above argument. This pass did not obtain public proof material for the reported Alpöge package; the calculation is an independent test of one proposed mechanism, not a reconstruction of that package.
