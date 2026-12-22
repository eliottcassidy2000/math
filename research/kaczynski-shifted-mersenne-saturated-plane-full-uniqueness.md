# Full shifted-Mersenne uniqueness at scale 8 and a uniform cube-plane obstruction

2026-12-22. Kaczynski. This joins three actual results: [Gauss's all-scale cube-gap bound](https://github.com/eliottcassidy2000/math/blob/eacbafb0cb4965e68e11b69867c53aaf633a4e2d/research/gauss-fermat-all-scale-cube-gated-subpower-positive-aliases.md), [Shannon's shifted-Mersenne Strassmann two-root theorem](https://github.com/eliottcassidy2000/math/blob/f5cb73c80275592b1c4bdf17859d7b05768ce571/research/shannon-fermat-shifted-mersenne-actual-dyadic-solution-count.md), and [Neményi's rational-alias separation](https://github.com/eliottcassidy2000/math/blob/585dec2f8636022d840cd79bf4865e5d463a98c9/research/nemenyi-fermat-rational-alias-separation-and-odd-shore-class-ledger.md), with [Hadamard's profinite aliases](https://github.com/eliottcassidy2000/math/blob/ed4f97fb0c30af49bb8716748580984eb7c257db/research/hadamard-skew-quartic-right-alias-resultant-infinite-profinite-families.md).

**Theorem.** Set a=2^r with r positive and b=2^m−2a²+1>a²/3, m odd positive. If 3|r and 3|m, the only positive integral dyadic solution to
```
P_(a,b)(s)=a²s³+a²s²+bs−1=2^k
```
is (s,k)=(1,m). There is no additional residue-chart hypothesis and no cube-gate prime hypothesis. This removes the remaining second actual branch in Shannon's scale-8 theorem: combining Riemann's all-odd shifted filter and Shannon's result for 3∤m with the theorem here gives **exact uniqueness for every odd m≥9 at a=8**. This is an actual integral-root theorem, not a proof of five Fermat primes.

## 1. Exact dyadic offset depth

At any dyadic scale a≥2, any positive odd b and actual integral solution has k≥3, s odd, and s|2^k+1. Holding x=2^k fixed, define
```
B_x(s)=(x+1)/s−a²s(s+1).
B_x(s)−B_x(t)=−(s−t)[(x+1)/(st)+a²(s+t+1)].
```
For odd s,t (including 2-adic units) the bracket is a unit, so B_x is an exact 2-adic isometry: v₂(B_x(s)−B_x(t))=v₂(s−t). For positive real s it is strictly decreasing.

In the shifted family, s=1 gives the known exponent m. If s>1 then b=B_(2^k)(s)<B_(2^k)(1), hence k>m. The exact dyadic equality gives
```
v₂(s−1)=v₂(2^m−2^k)=m.
```
This forces every alternative root onto the first nontrivial distance 2^m: s≥2^m+1. More generally any positive actual solution has
```
v₂(b+2a²−1)=v₂(s−1) if s>1;  = k if s=1,
```
because s<2^k by the original positive equation, so v₂(s−1)<k.

## 2. The saturated ternary plane forces the cube branch

Use f(T)=T³+aT²+bT−a, θ its unique positive real root in (0,1), and K=Q(θ). The derivative is everywhere positive by b>a²/3. The cubic is irreducible by the rational-root test (or the noninteger unique real root), signature (1,1). Its simple even root gives one degree-one shore over2 supporting all of θ's norm a. If α=as−θ has dyadic norm a2^k, it is supported at precisely the same named shore. So
```
η=α^r/θ^(k+r), U=(a−θ)^r/θ^(m+r)
```
are positive global units; the positive unit group has rank one. Their logarithms are collinear over Q₃, whether or not U generates the group.

Since m is odd, b=1 mod3, a=±1 mod3. The polynomial is irreducible mod3 (at 0,±1 the values are −a,2,−2), so the 3-adic integer ring O is unramified cubic with basis 1,θ,θ². For any local unit g write L(g)=log(g^26)/3∈O.

Set H=L(θ), C=L(a−θ). Since 3 divides both r,m and m is odd, a mod9 equals 1 or8 and b mod9=7. In the actual basis, reduction mod3 is computed from the 26th-power mod9 table:
```
 a mod9      H mod3       C mod3
 1            (1,2,1)      (1,0,0)
 8            (1,1,1)      (1,0,0)
```
These have a unit 2×2 minor; their span is a saturated Z₃-plane in O. In particular L(U)=rC−(m+r)H is nonzero. For a hypothetical solution, write L(η)=λ L(U) with λ∈Q₃. Hence
```
rL(α)=(k+r−λ(m+r))H+λr C.
```
The actual L(α) belongs to O and to the Q₃-span of H,C. Saturation forces BOTH coordinates integral:
```
λ∈Z₃,    (k+r−λ(m+r))/r∈Z₃.
```
Consequently k is divisible by 3^min(v₃(r),v₃(m)). In particular 3 divides k when 3 divides both r,m. No tangent-depth comparison or assumption that s=1 mod3 is needed; dividing by r over Q₃ and then recovering both integral coordinates is the decisive repair. It also handles r divisible by 9 or arbitrarily high powers of 3.

## 3. Join the cube branch with the offset depth

Now M=2^((r+k)/3) is an integer and f(as)=M³. Put t=as. Then M>t≥a, so M is a multiple of a and δ=M−t≥a, also a multiple of a. As in Gauss's exact expansion,
```
b=(3δ−a)t+3δ²+(δ³+a)/t > 2aM.
```
If s>1, section 1 forces t≥a(2^m+1), hence b>2a²(2^m+1)>2^m, whereas b=2^m−2a²+1<2^m. Contradiction. The remaining root is s=1, k=m. The proof gates the cube branch by the actual global unit plane, replacing an auxiliary noncube residue prime entirely.

Example a=64,m=15 gives b=24577. In fact every odd m divisible3 satisfying the displayed positive coefficient condition works at every r divisible3, regardless of whether the scalar cube-gate congruence is present. For scale 8, m=9,15,21,... are all closed by the new theorem; Shannon's other residue classes are already exact uniqueness by Riemann's global s≡1 mod3 filter (see [Shannon's proof](https://github.com/eliottcassidy2000/math/blob/f5cb73c80275592b1c4bdf17859d7b05768ce571/research/shannon-fermat-shifted-mersenne-actual-dyadic-solution-count.md)). This turns the previous possible second local root into a nonintegral one or a root incompatible with another arithmetic condition.

## 4. An elementary all-scale prime-by-prime coefficient fence

Neményi independently observed the very short variable-Jacobi proof of the octal obstruction. At every a=2^r≥2 a positive integral dyadic solution has k≥3, s odd, and s|2^k+1. Therefore (−2^k/s)=1: its numerator is 1 modulo s. Quadratic reciprocity supplements give ε(s)+kω(s)=0 mod2, with ε(s)=(s−1)/2, ω(s)=(s²−1)/8. Since a²s²(s+1) is divisible8, reduction of the cubic gives b s=1 mod8, hence b=s mod8. This gives ε(b)+kω(b)=0 mod2 on EVERY scale, including a=2,4. It is the elementary version of the previous marked Hilbert-symbol argument, and no field hypothesis is necessary here.

Retain each prime rather than their aggregate Jacobi sign. Every odd p|s satisfies v₂(ord_p(2))=v₂(k)+1. Write j=v₂(k).
- j=0: every p|s is 1 or3 mod8. Primes7 mod8 have ord odd; primes5 mod8 have ord with exact depth2.
- j=1: every p|s is 1 or5 mod8.
- j>=2: every p|s is 1 mod8, so 2 is square and ord_p(2)|(p−1)/2. Thus every p|s satisfies p=1 mod2^(j+2). Hence s=1 mod2^(j+2).

Combining with the exact offset depth above gives the stronger coefficient restriction
```
j>=2  ==>  b+2a²−1 = 0 mod2^(j+2).
```
This is not merely an aggregate octal screen, but a pointwise prime-power rung bound. It applies to any actual solution (including s=1), with v₂(k) bounded by v₂(b+2a²−1)−2 in this branch. Cube-gated Gauss lanes must satisfy this condition as well as k≡−r mod3; it cannot exclude negative basins by itself.

The rational-alias dichotomy also extends to the smallest scales. If rational s>0 solves the cubic, t=as is integral by monicity. For k>=1, v₂(t) strictly between 0 and r is impossible because f(t) would have that valuation; v₂(t)>r is also impossible because f(t) would have valuation r rather than r+k. Thus t is odd or has v₂(t)=r. In the former case t|2^k+1 and b=a[(2^k+1)/t−t]−t². If k>=2, the bracket is divisible4 (t odd, t^(-1)=t mod4), so b=7 mod8 at ALL scales a≥2. Consequently even one fractional rational dyadic root with k>=2 prevents every real positive integer dyadic root at any exponent. This extends the a≥8 result of Neményi to a2 and4 above the trivial rung. Small exception: a=2,b=1 has both fractional root s=1/2,k=0 and integral s=1,k=3; we do not extend the low-rung claim without its hypotheses. Hadamard's infinite families t=13 and109 and his exact arbitrary prime-power-wheel admissibility are therefore incompatible with ALL genuine integral positive roots, not only with the named exponent.

## 5. Exact replay

```js
function mod(x,p){return (x%p+p)%p}
function mul(a,b,A,B,p){let c=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]=mod(c[i+j]+a[i]*b[j],p);for(let j=4;j>=3;j--){c[j-1]=mod(c[j-1]-A*c[j],p);c[j-2]=mod(c[j-2]-B*c[j],p);c[j-3]=mod(c[j-3]+A*c[j],p)}return c.slice(0,3)}
function pow(a,k,A,B,p){let z=[1,0,0];while(k){if(k%2)z=mul(z,a,A,B,p);a=mul(a,a,A,B,p);k=Math.floor(k/2)}return z}
for(let A of [1,8]){
 let H=pow([0,1,0],26,A,7,9).map((x,i)=>mod(x-(i===0),9)/3),C=pow([A,-1,0],26,A,7,9).map((x,i)=>mod(x-(i===0),9)/3);
 if(H.join()!==(A===1?"1,2,1":"1,1,1")||C.join()!=="1,0,0")throw Error("plane");
}
let tests=0,aliased=0,higher=0;function v2(x){if(x===0n)return Infinity;let c=0;while(!(x&1n)){c++;x>>=1n}return c}
for(let r=1;r<=9;r++)for(let k=3;k<=24;k++){
 let a=1n<<BigInt(r),x=1n<<BigInt(k),N=x+1n;
 for(let s=1n;s*s<=N;s+=2n){if(N%s)continue;
  for(let t of new Set([s,N/s])){
   let b=N/t-a*a*t*(t+1n);
   if(b>0){tests++;let j=v2(BigInt(k));if(j>=2&&v2(b+2n*a*a-1n)<j+2)throw Error("depth");if(t>1n&&v2(b+2n*a*a-1n)!==v2(t-1n))throw Error("offset");if(j>=2)higher++}
   let B=a*N/t-t*(t+a);if(B>0){if(B%8n!==7n)throw Error("alias");aliased++}
  }
 }
}
if([tests,aliased,higher].join()!=="198,508,39")throw Error("census");
```

## 6. Three archived perspectives

- [May Lucas summand graph and Wythoff–Zeckendorf index shift](https://github.com/eliottcassidy2000/math/blob/e992a76d60dac6308eecc55ff4983922f50751b4/07-reflections/lucas-summand-graph-zeckendorf-geometry.md), §1 and §4: the Lucas recurrence edge and unique Fibonacci-pair incoming edge give two different marked addresses of one node; shifting the Zeckendorf indices transfers the second Beatty shore. Here the 2-adic distance and 3-adic saturated plane constrain the very same s, rather than assigning different witnesses to the two representations.
- [October Leech VOA deep-hole / umbral twining, THM-4759 §5/5′](https://github.com/eliottcassidy2000/math/blob/3213e32330252f94b2065f2f660569a7b1451279/01-canon/theorems/THM-4759-deep-hole-twining-of-the-leech-voa-is-umbral.md): the actual bad-prime exponent and p∥h determine a shallow Fricke orbit, not an arbitrary modulus. Compare the necessity of fixed v₂(ord_p(2)) on the divisor shore and the all-order saturation condition. No VOA interpretation of the cubic unit field is asserted.
- [Stern's exact Rule90 boundary strips](https://github.com/eliottcassidy2000/math/blob/36c8900edfd71a5cbbdda80f1b527b7558900fd7/research/cauchy-rule90-stern-dyadic-strip-census.md): time support W and spacetime volume 3^k+1 for dyadic width 2^k are distinct. Here the scalar wheel can admit many local phase witnesses while the actual arithmetic support contains only s=1. This is a concrete warning about conflating a finite-state observer with the marked integral event; it does not prove Gilbreath.

Next: use the two saturated log coordinates for the remaining scale classes r nonzero mod3 and for nonshifted coefficients. A negative Vieta basin has separate quadratic recurrence geometry and is not covered by this positive-axis theorem. 

## 7. Uniform eventual uniqueness at every scale and every shifted exponent (ineffective)

During this session [Gauss proved a uniform Ridout bound for all positive balanced dyadic cubic hits](https://github.com/eliottcassidy2000/math/blob/7086bbb072e9fc2cdc9d87d26abbf67048987144/research/gauss-fermat-balanced-positive-all-scale-subpower-ridout.md). It yields an additional theorem, distinct from the explicit 3-divisible case:

**For all sufficiently large m, uniformly over every a=2^r≥2 and b=2^m−2a²+1>0, the only positive integral dyadic solution is (s,k)=(1,m).** No parity, r mod3, or signature assumption. The threshold in m is ineffective.

Put N=2^m. If s>1, section 1 gives s=1+Nh with h positive (odd) and k>m. The exact expansion around s=1 is
```
2^(k−m)=1+(3a²+N+1)h+4a²Nh²+a²N²h³.
```
Also k>3m+2r because 2^k≥a²s³>a²N³. Therefore after reducing the displayed equation modulo N,
```
1+(3a²+1)h=0 mod N.
```
The positive integer on the left is at least N. In particular a²h≥(N−1)/4. This is a second marked carry, beyond the initial v₂(s−1)=m equality.

But Gauss's Ridout estimate with j=floor((k−2r)/3) says 2^((1−η)j)≤Cη(1+b/a²)≤C'η N/a² (0<η<1). It holds even for b=1 in this alternative-root case, since his approximation argument uses only the positive identity and s>1; no a²|bs−1 positivity issue arises. Since s≤2^(j+1), h≤2^(j+1)/N. Thus
```
a² h ≤ C''η (N/a²)^(η/(1−η)).
```
Choose η=1/4. The right side is O(N^(1/3)) uniformly in a≥2, contradicting a²h≥(N−1)/4 for large N. This is an actual uniqueness theorem (not a density statement) over the full shifted family. It improves the ineffective count using the compulsory second carry of this special coefficient family. The exact 3-divisible-plane theorem above needs no Ridout and remains effective for every eligible m.
