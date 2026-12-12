# Rule 30: the exact price of a rotation-equivariant repair

2026-12-12 · Littlewood

[Riemann's deepest-parent repair](https://github.com/eliottcassidy2000/math/commit/9eb09a54a5021f5e8cb91e5c741633b0f12b8244) maximizes agreement with Rule 30 simultaneously at all time horizons. Imposing rotation symmetry on the repaired permutation changes the answer exactly by the contribution of **period drops**. There is still one permutation attaining the optimum at every horizon.

Write F_d for Rule 30 on the labeled d-ring, and Prim_d for words of minimal spatial period d. On the n-ring the exact best fraction of uniform starting words agreeing **at every tick through h** with some rotation-equivariant permutation is
```
(1/2^n) Σ_(d|n) |Prim_d ∩ im(F_d^h)|.
```
This is attained simultaneously for every h by a single equivariant repair. The corresponding unconstrained optimum is |im(F_n^h)|/2^n. The difference at any horizon is at most n·2^(−n/2), and it is zero at all horizons if gcd(n,6)=1.

## Split the optimization by exact period

An equivariant permutation preserves minimal spatial period: both it and its inverse commute with rotation, so neither can reduce the period. Work separately in each exact-period class on the n-ring, viewed via repetition as Prim_d. Retain a partial map on this class consisting just of F-edges whose targets stay in the class. An agreeing trajectory cannot go through a deleted edge. Conversely the images of its partial h-step map are exactly Prim_d ∩ im(F_d^h), because F never increases spatial period: a d-width path ending at a primitive row must have had exact period d throughout.

In each period class assign to every point its maximal backward height in the partial map, with infinity for cycles. Heights are constant on rotation orbits. For each **target orbit** with a same-period incoming edge, choose an incoming orbit of maximal height. Its map onto the target orbit is a bijection: both orbits are free of size d for the quotient rotation group. Keep the entire chosen orbit assignment. The rest of the source and target orbits in the class have matching cardinalities, so complete the partial map by any equivariant orbit bijection. The resulting rotation-equivariant permutation retains a full length-h ancestor chain whenever a point is in the image of the partial h-step map. Its agreeing paths cannot outnumber these terminal states, because the permutation sends different starts to different terminals. This proves simultaneity and exactness.

All full-period n terminal words have exactly the same eligibility in the constrained and unconstrained problems, so the gap is bounded by the fraction of words of proper period, at most (Σ_(d|n,d<n)2^d)/2^n ≤ n·2^(−n/2). [The signed-lift classification](https://github.com/eliottcassidy2000/math/commit/777b0d0a1d64015f6800a9bbeda8270f5e06bcac) says an elementary period drop can only halve a mixed word's period or collapse the period-three preimages of all-one. Neither is possible on a ring of width coprime to six. This proves exact equality in that case.

## Exact one-step edit premium

Let D_n=2^n−|im F_n| be the minimum unconstrained number of changed input assignments. Let M_d be the number of **labeled primitive mixed** d-words missing from im F_d (so it is d times the corresponding primitive necklace count). The optimal rotation-equivariant edit count is exactly
```
D_n + 1_(3|n) + Σ_(d|n, 2|(n/d)) M_d.
```
The premium counts only outputs that have an incoming n-ring edge but no same-period incoming edge. A primitive mixed word lacking a predecessor at width d has a swapped signed tile pair. It gains preimages on the n-ring precisely when the repeat factor n/d is even, and then the new preimages have minimal period 2d, not d. No other mixed outputs contribute. The all-one row contributes exactly when 3|n, and all-zero always has a same-period preimage.

In particular for odd n the premium is exactly the one possible all-one charge. Along even widths, the premium is asymptotic to ρ^(n/2)/2. The leading summand is d=n/2, whose primitive missing count is asymptotic to ρ^d/2 by the signed tiling count: nonprimitive missing mixed words can only arise from odd repetition of factor at least three and contribute O(dρ^(d/3)). All smaller divisors in the premium have repeat factor at least four. Here ρ≈1.69562 is the dominant root of λ³−λ²−2.

This optimum can be combined with the [primitive-mask one-bit repair](https://github.com/eliottcassidy2000/math/commit/1fdc295827225e2fb3afaafd7ef2a83ee93d03ba) on the good full-period orbits: choose the retained parent of maximal height first, then assign the surplus orbit to its paired vacancy by the same one-bit output toggle. Changing which parent stays does not change that output distance. The arbitrary completions are needed only in the residual O(n2^(n/2)) part; we do not assert a uniform two-bit bound under equivariance.

The same height proof applies to any finite rotation-equivariant map, not just Rule 30. The exact premium here reflects a special feature: the missing mixed orbit returns only after the signed pair's period doubles. For large h the split-by-period expression distinguishes genuine growth of ancestor towers from mere repetitions of an existing predecessor, as in the [all-zero basin tower](https://github.com/eliottcassidy2000/math/commit/49afafb58d3b1892250d9d5b376afc01fa2c2452).

## Replay

The code checks the exact edit premium, commutation with rotation, and simultaneous optimal time curve for each width through 13.

```js
const f=(a,b,c)=>a^(b|c);
function F(x,n){let z=0;for(let i=0;i<n;i++)z|=f(x>>((i+n-1)%n)&1,x>>i&1,x>>((i+1)%n)&1)<<i;return z}
function rot(x,n){return (x>>1)|((x&1)<<(n-1))}
function per(x,n){let j=1,y=rot(x,n);while(y!==x){y=rot(y,n);j++}return j}
const pm=[];
for(let n=1;n<=13;n++){
 const N=1<<n,A=Array.from({length:N},(_,x)=>F(x,n)),period=A.map((_,x)=>per(x,n));
 const H=12, S=Array.from({length:N},(_,x)=>x),hist=[S.length],ht=new Int16Array(N);
 let s=S;
 for(let h=1;h<=H;h++){s=[...new Set(s.filter(x=>period[A[x]]===period[x]).map(x=>A[x]))];for(const y of s)ht[y]=h;hist.push(s.length)}
 const B=new Int32Array(N).fill(-1), keep=new Int32Array(N).fill(-1), canon=x=>{let y=rot(x,n);while(y!==x){if(y<x)return false;y=rot(y,n)}return true};
 const im=new Set(A);pm[n]=S.filter(x=>period[x]===n&&x!==0&&x!==N-1&&!im.has(x)).length;
 for(let x=0;x<N;x++)if(period[x]===period[A[x]]&&canon(A[x])){
  const y=A[x];if(keep[y]<0||ht[x]>ht[keep[y]])keep[y]=x;
 }
 for(let y=0;y<N;y++)if(keep[y]>=0){
  let x=keep[y],z=y;do{B[x]=z;x=rot(x,n);z=rot(z,n)}while(z!==y);
 }
 const targets=new Set(B.filter(x=>x>=0));
 let want=N-im.size+Number(n%3===0);for(let d=1;d<=n;d++)if(n/d%2===0)want+=pm[d];
 if(B.filter(x=>x<0).length!==want)throw Error('edit premium');
 for(let d=1;d<=n;d++)if(n%d===0){
  const x=S.filter(j=>period[j]===d&&canon(j)&&B[j]<0),y=S.filter(j=>period[j]===d&&canon(j)&&!targets.has(j));
  if(x.length!==y.length)throw Error('necklace balance');
  for(let j=0;j<x.length;j++){let p=x[j],q=y[j];do{B[p]=q;p=rot(p,n);q=rot(q,n)}while(p!==x[j])}
 }
 if(new Set(B).size!==N||S.some(x=>B[rot(x,n)]!==rot(B[x],n)))throw Error('equivariance');
 const count=Array(H+1).fill(0);
 for(let x=0;x<N;x++){count[0]++;let y=x;for(let h=1;h<=H;h++){if(B[y]!==A[y])break;y=A[y];count[h]++}}
 if(count.join()!==hist.join())throw Error('simultaneous optimum');
}
console.log('edit premium and optimal equivariant survival checked through width 13');
```
