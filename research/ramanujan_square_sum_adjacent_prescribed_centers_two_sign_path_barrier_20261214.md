# Adjacent prescribed centers force a larger height coefficient

Consider two prescribed positive distinct center labels \(C_1,C_2\). The intended graph consists of the two centers, their edge if specified, and \(r\) separate subdivided arms attached to each center; there are no edges between the arms of different centers. If \(C_1+C_2=s^2\), the central edge is mandatory in an induced embedding. Even **allowing** it, the maximum label satisfies
\[
 H(r)\ge (25/16-o(1))r^2
\]
for every such fixed pair. If \(s\) is coprime to 6, the stronger lower bound is \((9/4-o(1))r^2\), for instance at centers \(3,22\). This is a port-only obstruction and not an optimality claim. It explains why the nonsquare hypothesis of the [sharp shared-height theorem](https://github.com/eliottcassidy2000/math/blob/52c2fb2755970800c8f7b2f873ecf295c2782415/research/square_sum_fixed_center_families_shared_sharp_height_20261214.md) is essential even if the target graph is allowed to have its prescribed center edge rather than be disconnected.

## A general two-chart path count

For a primitive Pythagorean triple \((a,b,h)\) with \(a<b\), and sign \(e\in\{-1,1\}\), put
\[
  y=f_e(x)=\frac{bx+ehs}{a},\qquad z=\frac{hx+ebs}{a}.
\]
If \(y\) is integral then \(z\) is integral: multiply \(hx+ebs\) by the unit \(b\bmod a\), use the first numerator, and use \(b^2-h^2=-a^2\). Direct expansion gives \(x^2+y^2-z^2=s^2\). For all \(x\) above a fixed threshold \(L=L(a,b,s)\), \(y>x\) and \(z>0\). Each edge therefore produces a forbidden contact between port labels \(x^2-C_1,y^2-C_2\); reversing the chart roles produces another.

Use both signs if \(a\nmid2s\) and \(b\nmid2s\), and otherwise use either one sign only. Let \(q=2\) or \(1\) accordingly. Each \(x\) has at most one outgoing edge, since integrality fixes one residue modulo \(a\) per sign and for two signs those residues differ. There is at most one incoming edge, by the corresponding distinct residues modulo \(b\). Heights strictly increase along the arrows above \(L\), so the induced affine graph on \((L,M]\) is a disjoint union of directed paths.

A prescribed word of \(j\) signs determines exactly one progression for the starting root modulo \(a^j\). Indeed the \(j\)-fold numerator is affine in \(x\) with leading coefficient \(b^j\), a unit modulo \(a^j\); integrality at the last stage implies every earlier divisibility by reducing the composed numerator modulo \(a,a^2,\ldots,a^j\). The progressions for different words are disjoint because at each step the forward sign is unique. The final bound \(f_{e_j}\cdots f_{e_1}(x)\le M\) is \(x\le(a/b)^jM+O_{a,b,s}(1)\): the shifts form a geometric sum after division by \((b/a)^j\). Thus the number \(P_j(M)\) of directed \(j\)-edge subpaths is
\[
  P_j(M)=M(q/b)^j+O_{a,b,s}(q^j).
\]

For a path with \(m\) vertices, the alternating sum of its numbers of nonempty directed subpaths of lengths \(1,2,\ldots\) is \(\lfloor m/2\rfloor\), its matching size. Truncating the alternating sum after \(J\) terms has error bounded by \(P_{J+1}(M)\), by doing it on each path. Consequently this affine graph has matching size \(qM/(b+q)+o(M)\) (take \(M\to\infty\) and then \(J\to\infty\)). Its bipartite double, with a copy of each root in each center chart and both orientations of every physical edge, has **twice** that matching size: a physical matching provides disjoint contacts in both directions. It is exact for this double, since the double of a path splits into two paths of the same size.

## Consequence for height

The \(r\) ports of chart \(i\) must come from distinct positive roots \(x\le\sqrt{H+C_i}\). Take \(M=\lfloor\sqrt{H+\max(C_1,C_2)}\rfloor\). The two-chart bank contains \(2r\) sites selected out of at most \(2M\), and every disjoint contact forces at least one site missing, so
\[
  2r\le 2M-\frac{2q}{b+q}M+o(M),
  \qquad H\ge \left(\left(\frac{b+q}{b}\right)^2-o(1)\right) r^2 .
\]
The triple \((3,4,5)\) gives \(25/16\) with \(q=1\) and \(9/4\) with \(q=2\). For any fixed \(s\), more primitive directions can be tested by the divisibility rule, but this does not account for overlaps between directions. A fixed larger family inherits the bound from any one of its adjacent center pairs. Neither claim assumes that private leaves can be packed optimally at this scale.

**Dictionary.** The [twice-square residual path census](https://github.com/eliottcassidy2000/math/blob/93b33c8315e717059cd3909891ca4138b5456ef0/research/square_sum_residual_two_sign_paths_dyadic_tower_20261214.md) uses affine paths internal to a root chart. Across distinct prescribed centers the same path splits into two disjoint colored paths. This doubling, plus the switch from an irreducible to a split quadratic, is why a cross-center edge can force a leading loss even when each center alone has leading coefficient 1. For \(3,22\) the two self-tests are \(6,44\), both nonsquare, but their sum-test as a pair is \(25\).

### Exact replay

For \(s=5\), \(M=1000,10000,100000\) the two-sign physical matching counts are 324, 3322, 33326, and their two-chart counts are 648, 6644, 66652. The replay checks both the factorization and the two degree constraints; it also covers \(s=1,7,11,13\).

```js
for(const s of [1,5,7,11,13])for(const M of [1000,10000,100000]){
 const nx=new Int32Array(M+1), pr=new Int32Array(M+1);
 for(let x=5*s+1;x<=M;x++)for(const e of [-1,1]){
  const n=4*x+e*5*s;if(n%3!==0||n/3>M)continue;
  const y=n/3,z=(5*x+e*4*s)/3;
  if(!(x<y)||nx[x]||pr[y]||!Number.isInteger(z)||x*x+y*y-z*z!==s*s)throw Error([s,x,y,z]);
  nx[x]=y;pr[y]=x;
 }
 let match=0;
 for(let x=5*s+1;x<=M;x++)if(!pr[x]){let n=0;for(let y=x;y;y=nx[y])n++;match+=Math.floor(n/2);}
 console.log(s,M,match,2*match);
}
```
