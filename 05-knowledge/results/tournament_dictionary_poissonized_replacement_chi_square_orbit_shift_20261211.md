# Orbit mass shifts the Poissonized replacement chi-square window

**PROVED.** For the rate-one-per-vertex palette replacement walk let \(E=\binom n2\), and let \(M\) be the size of the labeled orbit of the initial quotient chart. For a uniformly sampled starting chart, with probability tending to one, the total chi-square distance has limit
\[
 \chi^2\bigl(t_n(c)\bigr)\longrightarrow e^{-2c},\qquad
 t_n(c)=\frac{E\log p-\log M}{2n}+\frac cn .
\]
This holds after relabeling, optionally after merging converse, and for an additive palette after also quotienting vertex gauges. Here \(M=n!\) in the ordinary relabeling setting with high probability; in the gauge setting the corresponding typical orbit has size \(n!p^{n-1}\). A genuinely nontrivial converse doubles that size on a typical orbit. Thus forgetting labels advances the chi-square center by \(\log(n!)/(2n)\), asymptotic to \(\tfrac12\log n-\tfrac12\), even though the leading center is linear in \(n\). This is distinct from the [TV cutoff](tournament_dictionary_vertex_replacement_worst_and_typical_cutoff_20261211.md), and from the fixed-step chi-square threshold. The same orbit-centered profile also holds for the transitive tournament in the ordinary relabeling quotient, a nongeneric start for the TV question.

## Rare return and exact survivor factors

By reversibility,
\(\chi^2_x(t)+1=P_{2t}(x,x)/\pi(x)\), with \(\pi(x)=M/p^E\). At time \(2t\), let \(\rho=e^{-2t}\), and let \(U\) be the untouched set (each vertex retained independently with probability \(\rho\)). Conditional on \(U\) of size \(k\), the retained induced chart is fixed and every other edge is independent uniform. Thus the return likelihood divided by stationarity is \(p^{\binom k2}\) times the fraction of the orbit agreeing with the initial chart on \(U\). For \(k<2\) this factor is one. At \(k=n\) it is \(p^E/M\), so the all-untouched contribution is \(\rho^n p^E/M=e^{-2c}\) at the displayed center.

The task is to rule out a second contribution from almost-full survivor sets, where the crude bound \(p^{\binom k2}\) would lose the entire orbit-size correction. For a typical random chart and \(k\ge n-O(\log n)\), every injection of \(U\) into the initial chart preserving its colors is the identity on \(U\). With gauge allowed, only an identity injection with constant gauge on \(U\) can agree; with nontrivial converse allowed, no converse injection can agree. Here is the uniform rigidity argument.

## Rigidity of almost-full induced charts

Fix \(U\) with \(|U|=n-j,\ j\le C\log n\), and an injection \(\varphi:U\to[n]\) moving \(r\) of those vertices. A prescribed color comparison from one unordered edge coordinate to another is a bijection of their colors, whether it uses reversal or a fixed translation. Distinct comparisons form paths and cycles on the independent edge variables because the edge map is a partial bijection. A collection of \(a\) non-self comparisons thus has probability at most \(p^{-a/2}\): a path pays fully and a cycle of length at least two can save at most one factor.

For \(1\le r\le |U|/2\), compare just edges between moved and fixed vertices. There are \(r(|U|-r)\) non-self comparisons. There are at most \(n^{2r}\) such injections for fixed \(U\). If gauges are allowed without converse, the gauge on all fixed vertices must be constant (their comparisons already agree), so after subtracting that constant there are at most \(p^r\) gauge assignments on \(U\). This suffices for a union bound even after the \(\exp(O(\log^2 n))\) choices of \(U\). If \(r>|U|/2\), at most \(\binom{|U|-r}{2}+r/2\) unordered edges map to themselves (the second term is for swapped pairs). There are \(\Omega(n^2)\) non-self constraints, which overwhelm all \(\exp(O(n\log n))\) simultaneous choices of injections and gauges. When \(\varphi\) is the identity a gauge agreeing on \(U\) is necessarily constant there.

For nontrivial converse and at least \(|U|/2\) fixed vertices, restrict instead to pairs of fixed vertices. Without gauge each color must be fixed by the reversal, imposing a factor smaller than one per pair. In the additive gauge model converse is global reversal \(x\mapsto c_0-x\); with prescribed gauges the constraint is \(2x\) equal to a prescribed color. If doubling has proper kernel, this again costs a fixed factor per pair. On a group of exponent two and \(c_0\ne0\), the constraints on three fixed vertices are inconsistent (their gauge differences cannot all equal \(c_0\)); if \(c_0=0\) that converse is trivial. The large-\(r\) non-self argument applies unchanged to converse. This proves the stated rigidity with probability tending to one, including the typical full orbit sizes.

Under rigidity, for \(j=n-k=O(\log n)\) the number of orbit points extending \(T|_U\) is at most \(j!p^j\), with \(p^j\) absent without gauges: permute the \(j\) outside vertices and choose their gauge shifts after the common inside shift is set to zero. There is no converse agreement. The resulting partial-survivor contribution, divided by the all-untouched contribution, is bounded for each \(j\ge1\) by
\[
 (n)_j p^j M^{-j/n}e^{2cj/n}\,p^{-j(n-j)/2}.
\]
Here \((n)_j M^{-j/n}\le e^{O(j)}\) since \(M\ge n!\), so the sum for \(j=1,\ldots,\lceil C\log n\rceil\) vanishes. For the remaining \(2\le k\le n-C\log n\), the crude bound already suffices: \(\binom nk\rho^k p^{\binom k2}\le\exp[-(\log p)k(n-k)/2+O(k\log n)]\), uniformly using \(\log M=O(n\log n)\). Choose \(C\) large. Subtracting the baseline one changes the \(k\ge2\) summed contributions by at most \(\Pr(|U|\ge2)=o(1)\). Thus only the full-survivor term remains. This yields the profile for every start satisfying the rigidity property.

For the transitive ordinary tournament, the same calculation works without rarity of partial maps: the agreeing orbit fraction at size \(k\) is exactly \(1/k!\), because a uniform total order fixes the prescribed relative order on \(U\) with that probability. Relative to the rigidity estimate \(j!/n!\), this enlarges the almost-full terms only by \(\binom nj\); that factor is absorbed by \(p^{-j(n-j)/2}\). The other ranges are unchanged. Converse does not enlarge the transitive orbit, since the reverse order is isomorphic.

## Replay

Node; 252 exact prescribed-subset order computations check the transitive orbit fractions. The typical profile uses the rigidity/return proof and no statistical fit.

```js
function perms(a){return a.length?a.flatMap(i=>perms(a.filter(j=>j!==i)).map(p=>[i,...p])):[[]]}
function fac(n){let x=1;for(let i=2;i<=n;i++)x*=i;return x}
let checked=0;
for(let n=2;n<=7;n++){
 const P=perms(Array.from({length:n},(_,i)=>i));
 for(let mask=0;mask<1<<n;mask++){
  const U=Array.from({length:n},(_,i)=>i).filter(i=>mask>>i&1);
  let good=0;
  for(const pi of P){if(U.every((x,j)=>j===0||pi[U[j-1]]<pi[x]))good++;}
  if(good*fac(U.length)!==P.length)throw Error([n,mask,good]);
  checked++;
 }
}
console.log({checked});
```
