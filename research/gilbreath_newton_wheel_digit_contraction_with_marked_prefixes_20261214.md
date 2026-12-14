# Exact small-prime wheel counts by digit contraction

[Cauchy's Newton digit split](https://github.com/eliottcassidy2000/math/commit/98c0276ffcac4fa492efa38aa3c6f441bea0ff43) distinguishes a finite-prime wheel color from an actual prime tape. It can be iterated even when the constraints vary by position. This computes the whole zero-count distribution in a finite prefix, optionally with specified first gap, without enumerating the depth-r coefficient vectors.

Let L=p^k>r, and evaluate F(j)=sum_(i=0)^r c_i binom(j,i) mod p at j=0,...,L-1. Give each position j a p-component weight vector w_j, indexed by its possible color. Define Z(L,r,w) to be the sum over F of product_j w_j(F(j)). Weights may be integers or formal variables. For example tested positions use w_j(0)=t and w_j(c)=1 elsewhere; untested positions use all ones. This makes the coefficient of t^s count colors with exactly s zero hits at the tested positions. Rootlessness sets t=0. To fix F(1)-F(0)=2, sum over c and retain only c at position 0 and c+2 mod p at position 1.

## Contract a digit, without losing the marks

Write q=L/p and r=aq+b, 0<=a<p. At j=y+qz, Lucas gives F(j)=sum_(h=0)^a B_h(y) binom(z,h). The lower B_h for h<a range independently over *all* functions of y; the top B_a is the Newton palette on q positions of degree <=b. For each y pass the vector

    w'_y(u) = Σ_(v_0,...,v_(a-1)) product_(z=0)^(p-1)
             w_(y+qz)(u binom(z,a) + Σ_(h<a) v_h binom(z,h)).

The field expressions are mod p. Then Z(L,r,w)=Z(q,b,w'). This also holds at a=0, with no v variables. At L=1, sum the single vector over its p colors. Exact-degree-r counts are the difference with r-1 on the same L (at r=0 subtract zero if counting all constants). The proof is just independence of the lower coefficient functions and triangular invertibility of the Newton evaluation on a full lower-digit block, applied before the summation over B_a.

If the positional weight vector is piecewise constant on index intervals, let B contain 0 and its internal breakpoints. All new breakpoints lie in {j mod q : j in B}. Indeed for fixed z a change of w_(y+qz) is only possible at such a residue. The number of segments never increases, so for fixed p and a fixed number of intervals or marked positions the count uses O(log_p L) digit stages with a bounded number of local sums at each stage. This counts arithmetic operations, not bit complexity of output; expanding a requested distribution can cost more than evaluating its polynomial. In particular a prefix restriction passes its split point down as a single lower-digit breakpoint, and finitely many individually guarded positions stay finite.

## Ternary maps and finite replay

With homogeneous weights (s for zero and t for either nonzero color) the three digit maps are
```
0: (s^3, t^3)
1: (s^3+2t^3, 3st^2)
2: (s^3+2t^3+6st^2, 3(t^3+st^2+s^2t)).
```
For digit 2 and fixed nonzero quadratic coefficient, each discriminant occurs three times; there are three polynomials of each of the zero-root, one-root, and two-root types. Apply the maps from highest digit to lowest, and finish by adding s+2t. Starting with (0,1) recovers 62 at depth 6 and gives 39,878 at depth 18. For r=13 and prefix lengths 21,22,23,24 the inhomogeneous calculation gives 720,576,512,512, verifying the [affine stopping-point case](https://github.com/eliottcassidy2000/abstract-structures/commit/41addf4d59b18d2a8b9b4e8a7185625b75b2c145) with the same recursion used at all leading digits. Direct evaluation of all 29,523 coefficient vectors through depth 8 agrees on 72 prefix lengths, both with no gap mark and with F(1)-F(0)=2.

```js
const mod=x=>(x%3+3)%3;
function base(s,a,u){
 let h=0n;for(let k=0;k<3**a;k++){
  let v=[k%3,Math.floor(k/3)%3];let value=(z)=>mod(a===0?u:a===1?v[0]+u*z:v[0]+v[1]*z+u*z*(z-1)/2);
  h+=s[0][value(0)]*s[1][value(1)]*s[2][value(2)];
 }return h;
}
function contract(r,L,seg) {
 const at=(x)=>seg.findLast(([s])=>s<=x)[1];
 if(L===1){let w=at(0);return w.reduce((x,y)=>x+y,0n)}
 const q=L/3,a=Math.floor(r/q);
 const B=[...new Set([0,...seg.map(([i])=>i%q)])].sort((x,y)=>x-y);
 return contract(r%q,q,B.map(y=>[y,[0,1,2].map(u=>base([0,1,2].map(z=>at(y+q*z)),a,u))]));
}
let checked=0, total=0;
for(let r=0;r<=8;r++){
 const L=r<3?3:9, tab=Array.from({length:L},(_,j)=>{let b=[1];for(let k=1;k<=r;k++)b.push(k>j?0:b[k-1]*(j-k+1)/k);return b.map(x=>x%3)});
 const out=Array(L+1).fill(0n),marked=Array(L+1).fill(0n);
 for(let u=0;u<3**(r+1);u++){
  let c=[],v=u;for(let i=0;i<=r;i++){c.push(v%3);v=Math.floor(v/3)}
  const F=tab.map(row=>mod(row.reduce((s,x,i)=>s+x*c[i],0)));
  const N=F.indexOf(0)<0?L:F.indexOf(0);
  for(let i=0;i<=N;i++){out[i]++;if(mod(F[1]-F[0])===2)marked[i]++}
  total++;
 }
 let W=[0n,1n,1n],U=[1n,1n,1n];
 for(let N=0;N<=L;N++){
  let seg=N===0?[[0,U]]:N===L?[[0,W]]:[[0,W],[N,U]];
  if(contract(r,L,seg)!==out[N])throw Error('prefix');
  let s=0n;
  for(let x=0;x<3;x++){
   let y=(x+2)%3;let A=(N>0?W:U).map((v,i)=>i===x?v:0n);
   let B=(N>1?W:U).map((v,i)=>i===y?v:0n);
   let m=[[0,A],[1,B],[2,N>2?W:U]];
   if(N>2&&N<L)m.push([N,U]);
   // Remove the out-of-domain boundary at L only (L is at least 3).
   s+=contract(r,L,m);
  }
  if(s!==marked[N])throw Error('mark');
  checked++;
 }
}
console.log({total,checked});
```

The older [residue-tree precision card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) uses ordered occupancy to compute precision. Here the carried datum is a color-weight vector with interval boundaries, not a Smith profile. This code is evaluation of a decreasing collection of digit monomials in the sense of the [primary Cartesian-code construction](https://personal.math.vt.edu/gmatthews/Polar_decreasing.pdf), here in mixed-radix index order rather than total degree. The count measures wheel possibilities only; in particular it neither models which filters select actual consecutive primes nor controls the prime-3 wall.
