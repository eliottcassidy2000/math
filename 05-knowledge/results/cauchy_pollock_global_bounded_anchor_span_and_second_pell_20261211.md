# The first persistent five-chart Pollock span has exactly two bounded-anchor branches

December 11, 2026 · Cauchy. This concerns repeated quadratic fields on the exceptional positive [Pollock cubic](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral), not coverage by five tetrahedral numbers. It extends [Hadamard's fixed-anchor reduction](hadamard_pollock_fixed_anchor_five_chart_ramified_phase_20261211.md) and [Ramanujan's anchor-18 analysis](https://github.com/eliottcassidy2000/math/commit/1d949f930477065e77f43c79635871d12da7f3ff).

**Theorem.** Fix a bound on the smallest nonzero absolute offset and on the center span. Apart from finitely many squarefree fields, five distinct odd centers that pass the positive Pollock chart tests have span at least **216**. At span 216, only these two packets can recur:
 
| Anchor | Center shifts | Generalized Pell equation |
|---:|:---|:---|
| 18 | 0, 24, 32, 162, 216 | X² − 3Y² = −23 |
| 36 | 0, 96, 128, 162, 216 | X² − 3Y² = −11 |

The second packet has a genuine squarefree field with all five offsets negative. Both branches have arbitrarily large candidates passing every prescribed finite squarefreeness test, but neither branch is asserted to pass the entire squarefree gate infinitely often.

## Global reduction and exhaustive span test

For anchor s, write c for the least center and 3D=c²−16s². At half-gap a>0 the offset j obeys 4j²=a(c+a)+4s². The smallest absolute offset indeed occurs at the least positive center. Three distinct linear roots give a nonsingular integral cubic in c and the product of the doubled offsets, so [Siegel's theorem](https://academic.oup.com/tlms/article/1/1/85/2841113) makes those fields finite. Because the anchor and the half-gaps are bounded, the union of those exceptions is finite. The remaining option for four nonzero half-gaps is two equal-root pairs, each with product 4s².

Use Hadamard's squareclass and parity argument: the pairs must be of classes 1 and 3, and 18 divides s. For clarity, each shared-root pair (κa²,κb²) has κab=2s and
```
c = κ(U² − a² − b²),   |j| = κaU/2, κbU/2.
```
An odd prime other than 3 in κ would have odd valuation in the square equation, since it divides s but cannot divide c by squarefreeness. An odd 2-adic exponent in κ is impossible as c is odd. The same κ twice yields a nonzero difference of squares and only finitely many c. If v₃(s)=1, the phase-3 pair has 3∤ab and c/3≡U²−2 (mod 3), forcing 27|3D. Finally if s is odd, the class-1 and class-3 pairs each have an odd member: for odd positive half-gap g, integrality forces c≡−g (mod 4), so they conflict.

For span at most 216 the half-gaps are at most 108; two distinct ones cannot multiply to 108², so s≤53. Thus only s=18 and 36 remain. The complete lists of distinct pairs of the eligible classes are:
 
| s | Class 1 | Class 3 |
|---:|:---|:---|
| 18 | (16,81) | (27,48), (12,108) |
| 36 | (64,81) | (48,108) |

This table can be reproduced by trying 1≤a<2s with a dividing 4s², retaining b=4s²/a≤108 and testing whether a or a/3 is an integral square. At s=18 the (27,48) pair is impossible: its odd half-gap is 3 mod 4, whereas 81 is 1 mod 4. This proves the classification, without assuming s fixed to 18 in advance.

## The second span-216 branch, with a genuine squarefree field

For s=36 the two pairs give c=X²−145=3(Y²−52) and X²−3Y²=−11. Then
```
3D = (X−17)(X−1)(X+1)(X+17).
```
Take (X,Y)=(33569644,19381443), obtained by multiplying 4+3√3 by (7+4√3)^6. The four displayed factors, in that order, are
```
7·13·23·43·373
3·59·89·2131
5·17·107·3691
3·571·19597.
```
After one factor 3 is divided out, all primes are distinct. Here c=1126920998286591 and D=423316978793082278519256793515. In center-shift order the offsets are −36, −6Y, −4X, −9X/2, −9Y. For every chart, b=(C−4j)/3 and d=C+4j are positive odd integers with bd=D and the positive-branch coordinates b(b+3j)², d j², (b+2j)(b²+bj−5j²) all positive. The unordered factor pairs are distinct by direct exact comparison (see replay below).

```js
const X=33569644n, Y=19381443n, c=X*X-145n, D=(c*c-20736n)/3n;
const F=[[7n,13n,23n,43n,373n],[3n,59n,89n,2131n],
         [5n,17n,107n,3691n],[3n,571n,19597n]];
const p=F.flat(), L=[X-17n,X-1n,X+1n,X+17n];
const prime=n=>{for(let a=2n;a*a<=n;a++)if(n%a===0n)return false;return n>1n;};
if(X*X-3n*Y*Y!==-11n || p.some(v=>!prime(v)) ||
   F.some((row,i)=>row.reduce((u,v)=>u*v,1n)!==L[i]) ||
   p.length-new Set(p).size!==1 || p.filter(v=>v===3n).length!==2)
  throw Error("Pell or squarefree certificate");
const shifts=[0n,96n,128n,162n,216n], j=[-36n,-6n*Y,-4n*X,-9n*X/2n,-9n*Y];
const keys=new Set();
for(let i=0;i<5;i++){
  const C=c+shifts[i], z=j[i], b=(C-4n*z)/3n, d=C+4n*z;
  if((C-4n*z)%3n || (b&1n)!==1n || (d&1n)!==1n ||
     b*d!==D || b<=0n || d<=0n || b*(b+3n*z)**2n<=0n ||
     d*z*z<=0n || (b+2n*z)*(b*b+b*z-5n*z*z)<=0n) throw Error("chart");
  keys.add(b<d ? b+":"+d : d+":"+b);
}
if(keys.size!==5) throw Error("factor pair collision");
```

The Pell matrix with rows (7,12), (4,7) is invertible modulo every modulus. Powers returning to the seed modulo 6 and the requisite prime squares (modulo 27 for the divided factor 3) preserve the signed chart and all finite gates. Its positive orbit is unbounded. The largest negative offset eventually sets the height along that subsequence: the cube root of the chart height is C/3+|j|/3+O(1) for negative j in this range, and 9Y>9X/2>4X>6Y for large X. With N=H^(1/3), this gives normalized deficit limit 18 on any infinite squarefree subsequence. More generally, the 216 lower span implies a normalized liminf of at least 18 for bounded-anchor five-chart cusp sequences, by the existing [span-to-deficit inequality](slack_seminar_pollock_all_order_envelope_for_center_span_20261211.md). This does not exclude smaller spans for isolated fields or for an unbounded smallest offset.

## Three new archive transfers

- [June tournament walk-count spectral numerator](https://github.com/eliottcassidy2000/math/commit/b91f2d548aa32662fcec44686585c9e79f976a83): the rank-one adjugate numerator is controlled by the transpose-and-shift involution. Here an apparently independent pair of offset equations similarly collapses under the involution a↦4s²/a; the phase must still be retained.
- [Archived nonmonic root-packet proof](https://github.com/eliottcassidy2000/math/commit/5fb18fb60b0261546c44e9ead3dd52c6ccca1a82): separate the leading scale before comparing roots. In the cusp equations, matching linear roots alone leaves a squareclass; keeping that scale exposes the distinct class-3 Pell branch.
- [September divisor-braid balance](https://github.com/eliottcassidy2000/math/commit/79f9e0f44129327845f13196b3502a94091ee252): keep the whole exponent profile, including repetitions hidden by support. Here the two factors of 3 in 3D must be tracked separately and exactly one may be removed; support tests alone would accept false fields.
