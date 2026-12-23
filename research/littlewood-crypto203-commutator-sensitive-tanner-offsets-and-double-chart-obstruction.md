# Commutator-sensitive Tanner offsets and double-chart collapse

Source [000203](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000203-tanner-codes-constant-rate/tex). Read the full nine substantive mathematical TeX sections: intro, idea, rate, distance, girth, group, twists, minors, related (no Lean build). The source's proof balances excess in a Lang translation series with Frobenius twists, uses a truncated Taylor root to interpolate on a cover, then descends using the fixed vectors of the translation p-group. Two separate refinements follow.

## 1. An actual rate-offset improvement when commutators are sparse

Let q=h_1...h_s, r_i=h_{i+1}...h_s and N_i^2=0 as in the source. For i!=j define c_ij by the exact polynomial degree of
```
(I+t N_i) N_j (I-t N_i)
  = N_j + t[N_i,N_j] - t^2 N_i N_j N_i.
```
Take c=0 if N_i,N_j commute (then the sandwich vanishes); c=1 if the commutator is nonzero but the sandwich vanishes; c=2 otherwise. The source uses 2 for every pair. We may use the smaller exact excess coefficients
```
b_ij=c_ij*r_i/r_j (j>i)
b_ij=c_ij*q*r_i/r_j (j<i)
o_i=sum_{j!=i} b_ij.
```
The proof is literal substitution in the source's translation lemma: the j-th factor of its conjugated C(x) has its nonconstant term divisible by x_j^{r_j}; its x_i-degree is at most c_ij*r_i or c_ij*q*r_i depending on order. Hence excess zero, also for each C(x^{q^k}). The telescoping yields W of excess at most r_i and the same translation property. A truncated Taylor polynomial in x_i then has degree <=D r_i+(P-1)o_i<P(o_i+1) for large P. Extracting terms at multiples of P gives degree <=o_i; all later cover interpolation and invariant descent steps are unchanged. Therefore *the same rate bound* product_i(l_i/q) holds at local degrees <=l_i+o_i-1. This modifies the actual proof, not just its numerical estimate. It does not halve the reciprocal pair of matrices in the source's projective-line theorem, which genuinely has c=2 both ways.

## 2. Odd cycle of nilpotents: optimal twist order among equal factors

Take s odd >=3, q=h^s, and the cyclic elementary matrices E_12,...,E_(s-1,s), t E_(s,1) over F_q[t]/(t^M), viewed as F_q-linear endomorphisms. Each squares to zero. Every unordered adjacent pair in the cyclic generator graph has commutator nonzero and both sandwiches zero (for M>=2), all other pairs commute. Thus c_ij is exactly the adjacency of the s-cycle. Each offset is the sum of h^d for the two forward cyclic distances d in the selected twist order.

An undirected edge contributes h^d+h^(s-d) to the sum of offsets, minimized by d=(s-1)/2 or (s+1)/2 by convexity. The maximum offset is at least the average, hence at least h^((s-1)/2)+h^((s+1)/2). Put the original cycle vertices at positions a*(s-1)/2 mod s (gcd=1); then every edge has these distances and each vertex has one of each. This attains the lower bound:
```
optimal uniform offset=h^((s-1)/2)+h^((s+1)/2).
```
For three generators the offset is h+h^2 rather than 2(h+h^2): at 27 it is 12 instead of 24, at 125 it is 30 instead of 60. At five generators it is h^2+h^3, giving 12 at q=32 instead of 60 and 36 at q=243 instead of 240. These are offsets, not rates themselves. For fixed q and increasing M the acting finite groups grow: the generators contain I+aE12, I+aE23, and I+a t E32 for every a (obtain the latter by successive commutators along 3→4→...→s→1→2). From I+a t^k E12 obtain I+a t^k E13 by commutator with I+E23, then I+a t^(k+1)E12 by commutator with I+tE32. The distinct powers give an additive subgroup of order q^M. Hence these are unbounded-length constant-rate families when l_i+offset<=q. No expansion or distance bound for these s-dimensional families is asserted here.

## 3. Finite-grid control: twisting both shores can collapse everything

Complement Riemann's one-axis chart dimension and Gauss's one-dimensional overlap test. On F_{p^e}^2 put a named chart type t(x) on each row and s(y) on each column. Require degree <p in y^{p^t(x)} and x^{p^s(y)} respectively. Suppose both type functions are constant on the cosets of the same chosen F_p-direction on their respective axes (directions on the two axes can differ). Write U_j=span{1,x^{p^j},...,x^{(p-1)p^j}}. Every used type group contains >=p points.

Two types on one axis overlap in constants on any pair of parallel F_p-lines whose displacement, normalized by their direction, is not in F_{p^g}, g=gcd(j-j',e). Proof: equality of two polynomials on the first line determines the affine change between their arguments (degree<p). Equality on the second then says a degree-<p polynomial is invariant under a nonzero translation, forcing it constant by its leading coefficient. This is the input to the following global claim.

If some row-type group contains such a pair of lines for a pair of distinct used column charts, every column is constant on the row-type strip, hence constant globally. Indeed row polynomials on that strip have p coefficient functions of x. For each column type, choose p distinct columns of that type; their evaluations invert a Vandermonde matrix on the row chart, so all p coefficient functions lie in the restriction of that column chart U_j to the strip. Intersect the two restrictions: by the preceding overlap test the coefficient functions are constant. Every column thus has >=p equal values and degree<p in its own chart, so is constant globally. If the row chart types are also mixed, all rows now share one function in two distinct degree-<p chart spaces, hence constant (their exponent sets are disjoint except 0). The entire code has dimension 1.

For prime e, distinct lines always meet the displacement test. If p^(e-1)>e, a row type must occur on at least two lines, so both nonuniform axes give dimension 1. This includes e=3,p=3 or5 (27 and125) and all p^2 for p>=3. More generally for a pair of used column charts with fixed-field degree g, if the number r of row types satisfies p^(e-g)>r, pigeonhole gives a row group with >p^(g-1) parallel lines and hence the same conclusion. Uniform/uniform gives dimension p^2; mixed/uniform gives p (with every chart type occupying >=p columns, apply the one-axis coefficient-vanishing argument).

The sole small prime-e exception p=e=2 has dimension two when both shores have a mixed parallel-line pattern. Normalize field coordinates and translate the two chart-zero lines to F2. A bilinear polynomial P=a+bX+cY+dXY on the F2×F2 block determines the board. At x,y outside F2, consistency of the two interpolation orders requires P(x,y^2)=P(x^2,y), or b+c+d(x+y)=0. Since x+y takes both F2 values, d=0 and b=c. Thus the two dimensions are one constant and one genuinely joint carry. At other points the consistency is automatic. A direct F4 elimination over all 256 independent row/column chart assignments confirms dimension2 on all 36 balanced/mixed-by-lines pairs (every 2-element subset of F4 is an affine F2-line). These are exact low local degree code dimensions, not assertions about the noncommuting source covers.

## Archive joins
[Rule90 finite Frobenius lift counts](https://github.com/eliottcassidy2000/math/blob/main/research/rule90_four_cycle_exact_finite_frobenius_lift_counts_20261214.md), [mixed quotient Frobenius cycle obstruction](https://github.com/eliottcassidy2000/math/blob/main/research/project11_actual_mixed_quotient_frobenius_cycle_obstruction.md), [Witt first-lift Reed–Solomon bottleneck](https://github.com/eliottcassidy2000/math/blob/main/research/witt-unramified-first-lift-bottlenecks-frobenius-rs-code.md), and [Gauss chart overlap/weighted Stepanov](https://github.com/eliottcassidy2000/math/commit/41bc6c0e49b32473b1af45a9cd762a2b386ff8fd). The commutator interaction graph allows cheaper twists in growing covers, while two-sided arbitrary mixing can annihilate almost the whole common code on the untwisted flat board. This is a local/global structural dichotomy, not a complete absolute-shtuka construction or a proof of Gilbreath.
