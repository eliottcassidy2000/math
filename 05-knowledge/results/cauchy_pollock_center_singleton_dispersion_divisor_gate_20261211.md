# Exact Pollock pair charts need center–singleton dispersion

For every sufficiently large **prime** \(m\equiv1704860323\bmod24K\), with \(K=49\cdot121\cdot19\cdot23\cdot47\), consider the targets
\[
 N=5T(m)+mD/2,\quad T(n)=(n^3-n)/6,\quad
 m^{2/3}/2\le D\le m^{2/3},\quad D\equiv220\bmod192K.
\]
For each fixed \(0<\eta<1/12\), **a proportion tending to one of these targets has no two-reflected-pair-plus-singleton representation** in which both the common center \(C\) is within \(m^{5/12-\eta}/2\) of \(m\) and the singleton \(w\) is within \(m^{5/12-\eta}/2\) of \(C\). The two pair radii are unrestricted apart from the arguments being nonnegative integers; \(C\) can be integral or half-integral.

This is distinct from the [logarithmic common-center desert](cauchy_pollock_logarithmic_common_center_desert_20261211.md), which excludes all singletons but only on a specially chosen sequence of centers and targets. Here the radius is polynomial, at every prime in the bank and for nearly all its defects, but requires a nearby singleton. It is also different from the [fixed-sum Clebsch shell](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md): no restriction is placed on the sum of indices or their entire spread. These targets still pass the [fixed-target simultaneous cubic–norm local tests](cauchy_pollock_fixed_target_genus_one_local_solvability_20261211.md). No result here rules out two different pair centers or unrestricted Pollock.

## A divisor bound for the doubled chart

Write \(C=m+b/2,\ w=C-v/2\), so \(b,v\in\mathbb Z\) have the same parity. Write the two radii as \(r/2,s/2\), with \(r,s\) integral and of the same parity as \(b\). If the five-term value is \(N\), set
\[
 H=5bm-2D+r^2+s^2-vw\in\mathbb Z.
\]
The exact two-pair identity gives
\[
 v^3-4v-5b^3+(20-12D)b=6H(2m+b). \tag{1}
\]
For example one can obtain (1) by expanding \(4T(C)+C(r^2+s^2)/4+T(w)\). For integer center and singleton this is the doubled version of the earlier quotient-cut cubic. It includes the half-integer case without treating \(D\) or \(H\) as formal rational variables.

Suppose \(|b|\le A,\ |v|\le U\), with \(1\le A\le m/2,\ 1\le U<m-2\). Equation (1) gives
\[
 |H|\ll \frac{U^3+A^3+m^{2/3}A+U+1}{m}.
\]
Fix \(v,H\) in this box. The center mark \(b\) must divide
\[
 F=v(v-2)(v+2)-12Hm.
\]
If \(F\ne0\), there are at most \(2\tau(|F|)=O_\epsilon(m^\epsilon)\) signed choices of \(b\ne0\); each fixes at most one \(D\) by (1). Here \(F\) is bounded by a fixed power of \(m\), so the elementary divisor bound is uniform in all the parameters. It follows that the number of possible defects contributed by these rows is at most
\[
 O_\epsilon\!\left(
 (U+1)\left[1+\frac{U^3+A^3+m^{2/3}A+U+1}{m}\right]m^\epsilon
 \right). \tag{2}
\]

The zero eliminant cannot be counted by a divisor bound. It is harmless here for a separate reason: prime \(m\) and \(|v|<m-2\) force \(v=0,\pm2\) if \(F=0\), and then \(H=0\). Substituting yields \(12D=20-5b^2\) if \(b\ne0\), outside the bank. For \(b=0\), (1) itself gives \(F=0\), so the singleton is \(m,m-1,m+1\). The radius sum of squares would have to be \(D/2,\ D/2+(m-1)/2,\ D/2-(m+1)/2\), respectively. The first two are \(110,33\bmod121\) on this bank and hence have odd 11-adic valuation; the last is negative. Therefore the entire \(b=0\) row is excluded. Formula (2) holds for all center rows, not just nonzero shifts \(H\).

Take \(A=U=m^{5/12-\eta}\), rounding down. Since \(A\ge m^{1/3}\) for large \(m\), the count is \(O_\epsilon(m^{2/3-4\eta+\epsilon}+m^{5/12-\eta+\epsilon})=o(m^{2/3})\). The bank contains \(\asymp m^{2/3}\) legal defects. The prime progression is reduced, so there are arbitrarily large such centers. In particular a fixed-target strategy allowing only the earlier exponent \(1/3+\delta\) on both marks cannot cover a positive fraction at a prime bank center when \(\delta<1/12\), even if it chooses the prime quotient shift after seeing \(D\). The real and prime-by-prime problem sees a different set from the physically positive integer selector.

One can also keep an explicit menu of \(H\)'s: for any set \(\mathcal H\) of integers polynomially bounded in \(m\), in the same \(U<m-2\) range, the number of possible defects is \(O_\epsilon((U+1)|\mathcal H|m^\epsilon)\). This follows from the same fixed-\((v,H)\) count and the separately eliminated zero rows. In particular with \(U\asymp m^{1/3+\delta}\), positive coverage requires a menu of size at least \(m^{1/3-\delta-o(1)}\). This is a necessary budget, not a construction at that budget.

## Old transfers and marked interpretation

- [July S97 divisor-chain rigidity](https://github.com/eliottcassidy2000/math/commit/42c54d4e60dd190a82d5a72337b04edc45166bc0) suggested bounding the number of legal marks by a divisibility constraint rather than per-candidate local tests. The present constraint is a finite divisor set, not a divisibility chain.
- [Session 83 weighted divisor boxes](https://github.com/eliottcassidy2000/math/commit/570a09da51e3a3a2110c9e6a3025a7e91bc5161f) suggested retaining the actual integer whose divisors parameterize the fibers, not only a count or residue image. The sign of \(b\), the half-integer parity and the quotient mark still matter.
- [HYP-9033 discriminant tower](https://github.com/eliottcassidy2000/math/commit/45d8382c20e01af6a45c1def226c98c6400ea279) suggested isolating the zero of the eliminant before applying a uniform fiber estimate. Here primality forces the three exceptional singleton offsets; no Keller or genus classification is used.

A tournament reader on the ordered arguments can retain the marked partition into two reflected pairs and singleton and encode vertex-order comparisons as arcs. The ordering alone does not determine \(b,v,H\), or their divisibility fiber; the exact metric coordinates are essential, just as in the distinction between a rounded score pattern and a marked current. The mathematical obstruction concerns those coordinates. The next live constructive question is whether dispersion of the center or singleton can be achieved via an explicit integer selector, or whether two independent centers provide a better chart.

The replay verifies 4,405 exact pair identities, 1,294 divisibility reconstructions, and 3,300 tests of the central norm exclusions.

```js
const T=x=>(x*x*x-x)/6;
let actual=0, fast=0;
for(const m of [17,23,31,43,61,79,97]){
 const limit=Math.min(13,m-3);
 const ds=Array.from({length:20},(_,i)=>i+1), seen=new Set(), reconstructed=new Set();
 for(let b=-limit;b<=limit;b++)for(let v=-limit;v<=limit;v++){
  if((b-v)&1)continue;
  const C2=2*m+b,w=(C2-v)/2;
  for(let r=b&1;r<=13;r+=2)for(let s=b&1;s<=13;s+=2){
   const a=[(C2-r)/2,(C2+r)/2,(C2-s)/2,(C2+s)/2,w];
   const N=a.reduce((x,y)=>x+T(y),0),D=2*(N-5*T(m))/m;
   if(!Number.isInteger(D))continue;
   const H=5*b*m-2*D+r*r+s*s-v*w;
   if(v**3-4*v-5*b**3+(20-12*D)*b!==6*H*C2)throw Error("paired identity");
   if(!b&&(H!==0||![0,2,-2].includes(v)))throw Error("center fiber");
   actual++;
  }
  if(!b)continue;
  for(const D of ds){
   const H=(v**3-4*v-5*b**3+(20-12*D)*b)/(6*C2);
   if(Number.isInteger(H))seen.add([b,v,D,H].join(","));
  }
 }
 for(let v=-limit;v<=limit;v++)for(let H=-400;H<=400;H++){
  const F=v**3-4*v-12*H*m;
  if(!F)continue;
  for(let b=-limit;b<=limit;b++)if(b&&!(F%b)&&!((b-v)&1)){
   const D=(F-5*b**3+20*b-6*H*b)/(12*b);
   if(ds.includes(D))reconstructed.add([b,v,D,H].join(","));
  }
 }
 if(seen.size!==reconstructed.size||[...seen].some(x=>!reconstructed.has(x)))throw Error("divisor enumeration");
 fast+=seen.size;
}
const K=49n*121n*19n*23n*47n, m0=1704860323n;
let gates=0;
for(let i=1n;i<=110n;i++)for(let j=0n;j<10n;j++){
 const m=m0+24n*K*i,D=220n+192n*K*j;
 const d=D/2n;
 const a=[d,d+(m-1n)/2n,d+(m*m-1n)/6n];
 if(a.map(x=>x%121n).join()!=="110,33,99")throw Error("central gate");
 gates+=3;
}
console.log(JSON.stringify({actual,fast,gates}));
```
