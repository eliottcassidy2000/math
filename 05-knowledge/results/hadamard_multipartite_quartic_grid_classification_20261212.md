# Classifying minimal fixed-radius grids: a quartic test beyond Chebyshev

[Hardy's Chebyshev construction](https://github.com/eliottcassidy2000/math/commit/08a24c73d6685902aaef36339947fc0b42b5bf26) gives m changing pairs hiding powers through m at every spacing. Here is an exact converse in terms of the center polynomial, plus two genuinely non-Chebyshev seven-center examples.

Let y₁<⋯<yₘ be the centers before scaling, P(X)=∏(X−y_i), and U_i,V_i the two positive squared radii at the same address. Write δ_i=U_i−V_i and L_i=U_i+V_i. A nontrivial trade on m pairs hides all power sums through degree m at every sufficiently large spacing h **if and only if**
```
δ_i = λ/P′(y_i) for one λ≠0;
L_i = L(y_i) for a polynomial L of degree at most 2;
1/P′(y_i)^2 = K(y_i) for a polynomial K of degree at most 4.
```
Thus the grid test is precisely the existence of a quartic inverse to P′² modulo P. Given such a real grid, a sufficiently large positive constant L already gives valid squared radii for a chosen nonzero λ. The test does not assert that those radii are rational.

A pair contributes 2 binom(k,2j) h^(k−2j)y_i^(k−2j)(U_i^j−V_i^j) in the j-th coefficient strip of p_k. Comparing j=1 for k=2,…,m makes δ orthogonal to degrees 0 through m−2, hence proportional to the monic barycentric vector 1/P′. For any sample vector f_i, orthogonality of δ_i f_i to powers 0 through m−r−2 is equivalent to f_i being sampled from a polynomial of degree at most r: barycentric interpolation gives inclusion, and the independent Vandermonde rows give equality of dimensions.

Now apply this with j=2 to f_i=L_i, giving degree at most 2, and j=3 to f_i=(3L_i²+δ_i²)/4, giving degree at most 4. If an indicated strip has no constraints, the interpolation bound is automatic at that small m. It follows that δ_i² has degree at most 4 as sampled data. Conversely the binomial identity for (L±δ)/2 gives U_i^j−V_i^j=δ_i times a polynomial in y_i of degree at most 2j−2: each L counts degree two and δ² degree four. Multiplying by y_i^(k−2j) leaves degree at most k−2≤m−2. Barycentric cancellation proves sufficiency. The first possible gap p_(m+1) always has leading term m(m+1)λ h^(m−1); for general quartic data there can also be lower spacing terms. Hardy's quadratic inverse and constant L make all of those lower terms vanish.

## Two non-Chebyshev seven-center grids

Take the symmetric center grid
```
0, ±1, ±sqrt(3), ±sqrt(v).
```
Since inverse-squared derivatives are even, the quartic test is precisely that the four values on the squared-center list s=(0,1,3,v) interpolate to a polynomial of degree at most two in s. At s=0 the value is 1/(9v²); at nonzero s it is
```
1 / [4s² ∏_(t in {1,3,v}, t≠s)(s−t)²].
```
Let D(v) be the third divided difference of these values in s. It is continuous for v>3. Direct rational substitution gives
```
D(4)=−1/2304,     D(5)=59/1152000,
D(13)=7/101237760, D(14)=−289/2020034016.
```
There is therefore a solution v in (4,5) and another in (13,14). Neither grid is an affine copy of the seven Chebyshev roots: after scaling the smallest positive center to 1, the second smallest squared center of that grid is 4 cos²(π/7)>3, whereas here it is exactly 3. Thus equal spacing is not the right test, and even Chebyshev centers are only a special case. The dividing line for a minimal all-scale trade is the quartic inverse condition, with rational-center or rational-radius existence a separate arithmetic question.
