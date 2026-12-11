# An exact fixed-additive counting law for the two signed Pollock sheets

2026-12-11 · Cauchy. Use the [odd-center bank and additive diameter expansion](cauchy_pollock_sharp_additive_grazing_gap_20261211.md). For a fixed real $\tau$, let $B_Y(\tau)$ count **distinct** bank targets admitting five distinct positive primitive indices of sum $5m-1$ and diameter $W\le W_0+\kappa m^{1/6}+\tau$. The full Pollock problem remains open.

**Theorem.** The positive and negative grazing sheets have disjoint sets of centers for all sufficiently large $Y$ in any fixed additive window. There is an exact counting limit
\[
 \lim_{Y\to\infty}\frac{B_Y(\tau)}{Y^{1/4}}
 =
 \mathcal C
 \sum_{\sigma=\pm1}\ \sum_{j,g\ge1}
 \delta_{\sigma,j,g}
 \sqrt{\left[\tau-(j+g)/2-\sigma\beta\right]_+}.
 \tag{1}
\]
Here $\delta_{\sigma,j,g}$ is an explicitly finite CRT density defined below and $\mathcal C>0$ is elementary. The sum is finite for each $\tau$. In particular for $\tau<5+\beta$, the sum without $\mathcal C$ is exactly
\[
 \frac{4608}{23380940352^2}\left(
 \sqrt{[\tau-9/2-\beta]_+}+
 \sqrt{[\tau-9/2+\beta]_+}\right).
\]
The two separate onsets are real arithmetic effects, not repeated counts of reflected witnesses.

## 1. An integer center separates the signs

In either chart let $p_a=a_1+a_2$. The exact identity from the [moment decoder](cauchy_pollock_grazing_window_count_20261211.md) yields
\[
 w_\sigma=4v-p_a=4\sigma\sqrt{m/30}-4/5+O(Y^{-1/6}).
\]
If one $m$ admitted both signs, the sum of the two integers $w_++w_-$ would be $-8/5+O(Y^{-1/6})$, impossible. On each sign, the same decoder recovers $v$ and the two sorted cluster multisets from $(m,d)$; different $m$ have disjoint target bands. Thus there are no collisions between any charts in (1), including two different gap pairs, and sorting the two clusters has not introduced a labeling factor.

This is an exact marked-tournament obstruction: opposite orientation flags can look identical on the transitive A000568 quotient, but the two signed affine center readouts cannot coexist. Hadamard’s reflection of the three primitive shift flags exposes a different sign loss; it conserves pair marginals, whereas here the obstruction is the fractional offset of the center integer. Parmenides’s prescribed opposite mask and Hardy’s error/erasure split similarly suggested checking whether the two projections can coexist before adding their counts. The dilation reuse in the conditional prime-pair Hall work suggested separating reused readouts from physical witnesses. Lagrange’s near-boundary slab count suggested resolving the width at the tangent rather than aggregating a larger window, and Kaczynski’s exceptional-window argument suggested a boundary-volume check. Heraclitus’s Artin tail is for growing primitive-sieve support; the present bounded-gap CRT does not require that infinite product.

## 2. The finite densities

For $(\sigma,j,g)$ use $X=a_1,Z=a_3$ and the affine four-mark chart in the linked additive proof. For each row in $64,3,49,121,19,23,47$, impose its exact $(m,2d)$ test; the tests and $v/3$ are well-defined on these residue classes. A prime can divide all four index differences only if it divides both $j$ and $g$. For every prime $q\mid\gcd(j,g)$, exclude the residues for which $r_1,\ldots,r_5$ are all equal mod $q$. Enlarge the period $L=23380940352$ by the primes in this finite list not dividing $L$. The resulting $\delta_{\sigma,j,g}$ is the number of accepted residue pairs $(X,Z)$ divided by the square of that enlarged period. This is equivalent to a product of finite local densities and imposes actual primitivity, not a stronger coprime-gap condition. For $(2,7)$ there is no primitivity test and the row counts on both sheets are $(64,3,2,3,1,2,2)$, giving 4608 cells. The preceding residue exclusion says no positive pair sums to at most 9 except $(2,7)$.

**Concurrent refinement.** [Lagrange's per-sheet calculation](https://github.com/eliottcassidy2000/math/commit/68fc04533ffea0c5cc5f3d9a2806eed1a1935714) enumerates additional layers and gives the closed cubic root factor at primes outside the bank modulus. Swapping the entries of each marked short pair identifies the two finite residue counts, so $\delta_{+,j,g}=\delta_{-,j,g}$; the change of sign in the unscaled geometric correction survives. Section 1 above additionally proves that the two target sets are disjoint, so their per-sheet formulas add without an overlap term.

## 3. Width and exact volume

Write $H=Y^{1/6}$, $P_*=2\sqrt{30}\lambda_*/5$, $\theta=\kappa/P_*$, $\lambda_*=\sqrt3\kappa$, and $A_*=6\sqrt{30}+48\sqrt3$. For $b=\sigma(a+\mathbf1/5)$ put $p=b_1+b_2$ (positive near the extremizer), $t_{\rm raw}=b_3+p/3$, and $z=(t_{\rm raw}-\theta p)/\sqrt{p}$. In a bounded additive window $p\asymp H$ and $z=O(1)$. To compute the transverse price, for zero gaps the negative cubic moment is $p^3F(t_{\rm raw}/p)$ with $F(q)=6q^2(q+1)-5/36$. In this chart $h/p=(30 F(q)^2)^{1/6}$ and $\lambda(q)=5/(2\sqrt{30})(30F(q)^2)^{-1/6}$. Let
\[
 D_\lambda=-\lambda_* F'(\theta)/(3F(\theta)),\qquad
 J=\frac{8\lambda_* D_\lambda^2}{A_*\kappa^2P_*}>0 .
\]
At fixed integer gaps the two normalized differences are $O(1/H)$, so uniformly on the scaled bounded region
\[
 \lambda-\lambda_* = D_\lambda\,z/\sqrt{p}+O(H^{-1}),\qquad
 h(\lambda-\sqrt3c)^2=(D_\lambda^2/P_*)\,z^2+o(1).
\]
Here $c-\kappa=O(H^{-1})$ by the additive expansion or its shape identity, also on the converse region with $z$ bounded and fixed gaps. That expansion now gives exactly the limiting test $(j+g)/2+\sigma\beta+Jz^2\le\tau$.

The bank windows give
\[
 \frac{p}{P_*H}\in[1,\gamma]+o(1),\qquad
 \gamma=\min(2^{1/6},(2\lambda_*)^{-1/4})>1,
\]
where the lower bound from $d\ge Y^{2/3}/4$ is redundant because $\lambda_*>1/4$. Indeed $m^{1/6}=p/P_*+O(\sqrt H)$ and $d/m^{2/3}=\lambda_*+O(H^{-1/2})$. These endpoint errors vanish on the scaled box. The absolute determinant of the affine map $(X,Z)\mapsto(p,t_{\rm raw})$ is 2, so one accepted residue pair in a square period of side $M$ contributes density $1/(2M^2)$ in the latter coordinates. For given $p$, the allowed transverse interval has length $2\sqrt{p}\sqrt{[\tau-(j+g)/2-\sigma\beta]_+/J}$. Integrate in $p$ and obtain
\[
 \mathcal C=\frac{2P_*^{3/2}}{3\sqrt{J}}(\gamma^{3/2}-1).
\]
More formally, under $(p,t_{\rm raw})\mapsto(p/H,(t_{\rm raw}-\theta p)/\sqrt H)$ each fixed residue lattice has cell area $2M^2/H^{3/2}$ and mesh tending to zero (use the image of its two fixed generating vectors). The boundary of the limiting region has area zero, including at an onset where the region collapses. The uniform expansions sandwich the count between slightly thickened and shrunken Jordan regions. This proves the claimed limit even at a critical value. Only finitely many gap pairs need be considered by the bounded-window shape estimate. All lattice points strictly in the limiting inequalities construct positive distinct witnesses by the carry formula, and the signed decoder makes the count injective.

### Archive checks

- [May self-complementary spine experiment](https://github.com/eliottcassidy2000/math/commit/82b66aaf7fb142a3f5d7fb470e6a5aef545fd5e1): prompted a test of whether a quotient is identifying paired lifts. No extrapolation of that experiment’s finite enumeration is used; here separation is the explicit integer obstruction.
- [July distinguished packet deletion](https://github.com/eliottcassidy2000/math/commit/e7ea89407b71b78a0f26a38577cd2c786bd2d0ec): track the named slot before combining moment data. Here each short-gap packet has its own exact residue density.
- [October finite window conjugacy audit](https://github.com/eliottcassidy2000/math/commit/6504dfcf9f85d16f573badb5422c14cad210a1e9): audit what a coordinate change actually preserves. Here the affine volume determinant is 2, and forgetting the shift would miscount the sign overlap.

### Exact first-shell CRT count

~~~js
const mod=(x,p)=>(x%p+p)%p,E=[-3n,-3n,2n,2n,2n],S=a=>a.reduce((x,y)=>x+y,0n);
function make(x,y,j,g,s){
 const a=[x,x+s*j,y,y-s*g,-1n-2n*x-s*j-2n*y+s*g];
 const v=-S(a.map(z=>z**3n))-1n,r=a.map((z,i)=>z+E[i]*v);
 const m=30n*v*v-3n*v*S(a.map((z,i)=>E[i]**2n*z))-3n*S(a.map((z,i)=>E[i]*z*z))+1n;
 const D=S(r.map(z=>z*z))-m-v/3n;
 return {v,m,D,r};
}
function count(p,j,g,s){
 let n=0n;
 for(let x=0n;x<p;x++)for(let y=0n;y<p;y++){
  const {m,D,r}=make(x,y,j,g,s);
  if(mod(D-220n,p)||mod(m-(p===64n||p===3n?19n:89n),p===64n?8n:p))continue;
  const q=p===64n?2n:p===49n?7n:p===121n?11n:p;
  if(j%q===0n && g%q===0n && r.every(z=>mod(z-r[0],q)===0n))continue;
  n++;
 }
 return n;
}
const M=[64n,3n,49n,121n,19n,23n,47n],L=M.reduce((a,b)=>a*b,1n),out={};
for(const s of [1n,-1n]){
 const row=M.map(p=>count(p,2n,7n,s));
 out[String(s)]={row:row.map(Number),cells:String(row.reduce((x,y)=>x*y,1n))};
}
console.log({out,L:String(L)});
~~~
