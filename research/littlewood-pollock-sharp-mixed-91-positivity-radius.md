# The sharp mixed-91 positivity radius is 27 + (11/179)^2

In the [split-center chart and mixed-prime construction](https://github.com/eliottcassidy2000/math/blob/ad5e57ee3333d303d5bb5567c6992a6733f2dfc1/research/pollock-split-prime-hexagonal-positivity-49-91.md), let \(a>0\) be an integer, and let \(Q>0\) be represented by \(x^2+3y^2\) with \(x\equiv y\bmod 2\). If \(91\mid Q\), the sharp uniform strict window for a representative with \(|x|<a,\ |y|<3a\) is \(Q<q_*a^2\), where \(q_*=27+(11/179)^2\). Equality fails at \(a=179,\ Q=865228=4\cdot91\cdot2377\). This concerns positive shifted indices in one chart; it does not guarantee four nonzero distinct tetrahedral summands or cover all Pollock targets.

## The two walls

The four allocations at split primes 7 and 13 provide four center angles, a common translate of \(\{\pm\delta\pm\epsilon\}\) modulo \(\pi/3\), with \(\tan\delta=1/(3\sqrt3)\), \(\tan\epsilon=\sqrt3/7\). The successive gaps are \(L,s,L,g\) up to cyclic shift, where \(L=2\delta\), \(s=2(\epsilon-\delta)\), and \(g=\pi/3-2(\epsilon+\delta)\). We have \(0<s<g<L<\pi/6\): direct multiplication gives \(\sin s=11\sqrt3/182\) and \((\cos g,\sin g)=(179,19\sqrt3)/182\); the cited four-allocation calculation shows \(L>g\).

For \(q=Q/a^2\) in \([27,28)\), the angular distance from vertical (modulo the units) must satisfy \(\ell<d<u\), where \(\ell=\arccos\sqrt{27/q}\) and \(u=\arcsin(1/\sqrt q)\). The inner endpoint is excluded even at 27. The nearest center is no longer necessarily usable.

For \(27\le q<q_*\), the inequalities \(2u>L,\ 2\ell<s,\ g+\ell<u\) all hold. The first is equivalent to \(q<28\). For the last, at \(q_*\) the addition formula gives
\[
 \sqrt{q_*}\sin(g+\ell_*)=\sqrt{27}\sin g +(11/179)\cos g=(171+11)/182=1.
\]
Both \(\ell_*\) and \(g\) lie below \(\pi/6\); hence \(g+\ell_*=u_*\). And \(\sin(2\ell_*)<22/(179\sqrt{27})<\sin s\) proves the middle inequality. Monotonicity gives the strict inequality for \(g+\ell\) below \(q_*\).

In a short gap, both ends are less than \(u\) away and at least one is strictly more than \(\ell\) away, since its length is greater than \(2\ell\). In a long gap a point more than \(\ell\) from both ends uses the nearer end since \(L<2u\). A point within \(\ell\) of an end uses the center across that end's neighboring short gap instead, at distance between \(s\) and \(g+\ell\). This includes the centers themselves. For \(q<27\) use the cited mixed-91 result.

## Equality certificate

Only two points meet the closed cuts in the first quadrant, each on a different wall. Sign changes do not give new cuts to test. Exact replay:

```js
const a=179,Q=865228, rows=[];
if (Q!==27*a*a+121 || Q%(4*91)!==0) throw Error("norm");
for(let x=0;x<=a;x++) for(let y=x%2;y<=3*a;y+=2)
  if(x*x+3*y*y===Q) rows.push([x,y]);
if(JSON.stringify(rows)!=="[[11,537],[179,527]]") throw Error(rows);
```

This sharp two-factor bound complements the [approach to 28 with increasing split depth](https://github.com/eliottcassidy2000/math/blob/73f7491b37069ad412b95057717df9c078b5dc4b/research/euler-pollock-approach-outer-radius-with-split-depth.md). The method can test any finite bank by merging the two allowed intervals per center, rather than replacing the bank by its maximum gap.