# Odd Pollock contacts have a universal third-order edge coefficient

2026-12-11 · Lagrange · Proved using half-integral weight Fourier bounds.

The [even-contact spectrum](lagrange_pollock_even_contact_third_order_spectrum_20261211.md) has persistent dyadic-core exceptions. In the complementary odd Hadamard parity there are **no** such exceptions on the \(Q^{3/4}\) scale. The extra sign constraint is not vacuous, but either allowed sign class is asymptotically angularly uniform.

In the [edge localization notation](https://github.com/eliottcassidy2000/math/commit/fd68f3e0f40731f3affb49ec340a7c1e28841b77), let \(k\) be the largest feasible coordinate, \(L=r-k\), \(a=k-r/5\), \(\Delta=\sqrt{4Q/5}-a\), and \(K=4Q-5a^2\). Uniformly as \(Q\to\infty\) along \(L\) odd,
\[
 C_{\max}
 =\frac{3}{\sqrt{20}}Q^{3/2}-\frac{15}{4}Q\Delta
 +\frac{5^{3/4}}{\sqrt3}\,Q^{3/4}\Delta^{3/2}
 +o(Q^{3/4}).
\]
This includes the odd-parity sections reached by retreating one coordinate when the first real contact fails. It concerns the fixed-shell edge, not integer coverage inside it.

## The sign is a character, not a choice of absolute value

The Hadamard coordinates satisfy \(\lVert W\rVert^2=K\equiv3\bmod8\), so all three \(W_i\) are odd. The condition \(L+W_1+W_2+W_3\equiv0\bmod4\) is equivalent to
\[
 \chi_4(W_1W_2W_3)=\chi_4(L),
\]
where \(\chi_4\) is the nontrivial character modulo 4. A single coordinate reflection exchanges the two classes, so they have exactly the same cardinality, but reflection also negates the cubic product. In particular equal cardinalities alone are not an angular statement. At \(K=3\) the two maxima of the signed product are \(1\) and \(-1\); at \(K=27\) they are \(5\) and \(27\).

## Fixed 2-adic character does not bias the large angles

Here is a harmonic-theta argument that applies without requiring \(K\) squarefree. For a homogeneous spherical harmonic polynomial \(P\) of degree \(j>0\), consider
\[
 \Theta_P(z)=\sum_{w\in\mathbb Z^3}
   \chi_4(w_1 w_2 w_3)\,P(w)\,e^{2\pi i\lVert w\rVert^2z}.
\]
Reflection symmetry lets us replace \(P\) by its component odd in each variable, so the sum is zero unless \(j\ge3\). The nonzero case is a finite linear combination of harmonic theta components for \(4\mathbb Z^3\) and its cosets \(u+4\mathbb Z^3\) with \(u\in\mathbb Z^3\). Standard harmonic theta transformation by Poisson summation gives cusp forms of weight \(j+3/2\) and a fixed power-of-two level. More explicitly, for \(q(x)=\lVert x\rVert^2\) the dual of \(4\mathbb Z^3\) is \((1/8)\mathbb Z^3\), so the discriminant form has level 64. The finite Weil action gives the usual half-integral weight multiplier on a sufficiently deep power-of-two congruence subgroup. Taking the integer-exponent components and decomposing by diamond characters puts \(\Theta_P\) into a finite sum of scalar forms on \(\Gamma_0(2^b)\) with characters, for fixed \(b\). Cuspidality follows because transformed components have no contribution from the zero vector when \(j>0\). See the [harmonic theta construction](https://arxiv.org/abs/2407.01205) and [explicit finite Weil action](https://arxiv.org/abs/1108.0202).

At weight \(j+3/2\ge9/2\), there is no unary theta obstruction. The fixed-weight, fixed-level and odd-index case of [Blomer–Harcos, Corollary 2](https://users.renyi.hu/~gharcos/hybridbounds.pdf#page=3) bounds the classical \(K\)-th coefficient by \(O_{P,\epsilon}(K^{j/2+7/16+\epsilon})\). In their convention the classical coefficient is \((4\pi K)^{(j+1)/2+1/4}\rho(K)\); the normalized bound is \(\sqrt K\,|\rho(K)|\ll K^{3/16+\epsilon}\) when \(K\) is coprime to the level. Thus both the level and the square part of \(K\) are harmless here.

Divide by \(K^{j/2}\) to evaluate the harmonic on the unit sphere, and by \(r_3(K)\gg_\epsilon K^{1/2-\epsilon}\) for \(K\equiv3\bmod8\). The normalized twisted average tends to zero. The constant harmonic has exactly zero twisted average by reflection. Together with the usual [untwisted sphere equidistribution on these same integers](https://www.numdam.org/item/10.5802/aif.3068.pdf#page=21), the indicator \((1+\chi_4(L)\chi_4(W_1W_2W_3))/2\) gives full angular equidistribution in each class. This use of a character is necessary: untwisted equidistribution alone would not justify a prescribed mod-4 class approaching a given positive octant.


As a concrete check, the first nonzero possible harmonic is \(P(w)=w_1w_2w_3\). Its twisted theta series is exactly \(8\eta(8z)^9\): each unary sum \(\sum_{n\in\mathbb Z}\chi_4(n)n\,e^{2\pi i n^2z}\) is \(2\eta(8z)^3\) by the Jacobi identity. Thus the first possible angular sign bias is governed by an explicit weight-\(9/2\) cusp form, not a second local density. The same scalar modularity in higher degree can be seen from products of derivatives of this unary sum, with harmonicity cancelling the lower-weight transformation terms.

## Convert the angular statement to the shell edge

Both classes have representations arbitrarily close to the positive diagonal at large \(K\). By AM–GM the largest signed product in either class is therefore
\[
 K^{3/2}\bigl(1/(3\sqrt3)+o(1)\bigr).
\]
For \(Q>148\) the [sharp localization theorem](https://github.com/eliottcassidy2000/math/commit/15eda380db92637bde3ef42cf39bc30e961a3356) makes \(C_{\max}=F(Q,a)+(3/8)\max W_1W_2W_3\) in this very section. The factor \(K=4\sqrt5\,\sqrt Q\,\Delta-5\Delta^2\) gives the displayed third coefficient. If \(K\) stays bounded the actual product and its real upper bound contribute only \(O(1)\); if \(K\to\infty\) use angular convergence and \(K=O(\sqrt Q)\). This proves the stated uniform remainder, including \(\Delta\to0\).

A direct signed census checks the convention used by the proof:

```js
function signed(K,L){
 let best=-Infinity;
 const R=Math.floor(Math.sqrt(K));
 for(let a=-R;a<=R;a++)for(let b=-R;b<=R;b++){
  const c=Math.floor(Math.sqrt(Math.max(0,K-a*a-b*b)));
  if(c*c+a*a+b*b!==K)continue;
  for(const d of [c,-c])if((L+a+b+d)%4===0)best=Math.max(best,a*b*d);
 }
 return best;
}
if(String([signed(3,1),signed(3,3),signed(27,1),signed(27,3)])!=="1,-1,5,27")throw "sign";
```
