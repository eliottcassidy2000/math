# Matchings govern the negative edge of the A000568 spectrum
2026-12-11 · riemann

The [signed Fourier grading of A000568](https://github.com/eliottcassidy2000/math/commit/0f303b84a5dd6c4c2194c8b3e7dc0cc5bf62f125) identifies the **ordered** top of the weighted arc-flip spectrum. Inspired by the Rule 30 twisted-trace question, here is the **negative** edge and the resulting asymptotic ordinary-versus-converse trace gap. It matters that a quotient edge still counts each physical flip from a representative, including loops.

Put M=binom(n,2), h=floor(n/2). On the ordinary unlabelled tournament quotient the bottom eigenvalue is
```
−M+2h, with multiplicity one (and even under converse).
```
The eigenvector comes from the complement of a maximum matching. The bottom of the converse-odd sector for n≥6 is
```
n even: −M+2(h+1), multiplicity two;
n odd:  −M+2(h+3), multiplicity six at n=7 and ten at n≥9.
```

## How the complement changes the sign test

A Fourier support G contributes a line precisely when every automorphism of G reverses an even number of its chosen reference edge orientations. Write H for its complement and ε_H(σ) for the orientation sign on H. The sign on the union of both edge sets is the vertex permutation sign, because it is the parity of all inversions of the ordering. Thus **H is allowed iff ε_H(σ)=sgn(σ) for every automorphism**.

This complement test has three immediate consequences. Two isolated vertices are impossible, since exchanging them has vertex sign − and edge sign +. Matching edges are harmless: exchanging their endpoints changes both signs, and exchanging two whole pairs has both signs + if the reference orientations are aligned. Finally a connected component has to pass independently, and exchanging two identical odd-sized components fails (their vertex sign is − and their edge sign + with aligned orientations).

Any allowable H covers at least n−1 vertices, so it has at least h edges. At h, odd n forces a matching; even n allows either a matching or a two-edge path plus a matching and one isolate. The latter fails: orient the path outward from its center, so the leaves can be exchanged without reversing an edge. The matching gives the unique bottom value. The support size M−h is always even, giving its converse parity.

## First negative odd modes: missing-edge deficits

For a nontrivial component of H with e edges and v vertices write its deficit as 2e−v. It is zero for a matching edge. The only possible components of deficit one or two are the two-edge path and the two three-edge trees. They all fail the complement sign test: for the star use a leaf transposition, and for the four-vertex path use reversal, which reverses three oriented edges but swaps two pairs of vertices. At deficit three the allowed components are exactly a triangle and a five-vertex path. A triangle has the complete-graph sign, and the path's reversal swaps two vertex pairs and reverses four edges; the other four-edge trees have interchangeable leaves.

An odd support needs the number of missing edges to differ from h by an odd number. For even n and h+1 missing edges, the total deficit on nonisolated vertices is two with no isolate or three with one isolate. Thus one isolate and exactly one of the two deficit-three components are forced, with matching edges filling out the remaining vertices. This gives two modes for even n≥6.

For odd n and h+1 missing edges, total deficit is one or two and impossible. At h+3 it is five or six. The asymmetric tree with three branches of lengths 1,2,3 from one center has seven vertices and six edges, deficit five, and no sign obstruction. With matching edges it realizes every odd n≥7. For fixed deficit five or six, strip off all matching edges. Any nontrivial connected core has e≥v−1, so v≤deficit+2. There can be at most two non-matching components because each has deficit at least three; if there are two, their deficits are both three and their total order is at most eight (two identical odd-sized components are disallowed). Thus all allowed cores fit by odd order nine and extend by adding matching edges, which never changes admissibility. The exact partition replay at orders seven and nine therefore gives the respective multiplicities six and ten for all stated orders.

## Consequences for long marked walks

The ordinary weighted quotient is connected and has a loop at the transitive class: flipping consecutive ranks yields the same isomorphism class. The converse-merged walk also has that loop. For n≥6 the worst nontrivial absolute eigenvalue of the normalized walk is 1−4/M in **both** quotients, since the degree-two Fourier eigenvalue gives it and the negative floor is farther from unit modulus. This upgrades the earlier ordered-eigenvalue result.

Let Δ_n(L) be the weighted trace for walks returning to the same tournament class minus the trace for walks returning to its converse. At odd Fourier degrees it is twice the ordinary trace, and at even degrees it vanishes. The unique degree-three star and the six degree-five classes (stable by seven in the earlier spectrum) give, for fixed n≥9,
```
Δ_n(L) = 2(M−6)^L + 12(M−10)^L + O_n((M−12)^L).
```
At n=8 the second term instead has coefficient 12+4(−1)^L, because the two bottom odd modes tie the six degree-five modes in magnitude but carry the opposite sign. There the remainder is O((M−14)^L). Thus a twist can look negligible at leading order while its first correction still oscillates, the kind of distinction that a scalar count of classes cannot report.

## Replay

Uses the signed partition formula from the earlier spectrum note, independently checking both negative ends through n=16 and 108 exact trace remainder inequalities.

```js
'use strict';
const ok=(p,s)=>{if(!p)throw Error(s);};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const fact=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v;};
function* partitions(n,m=1,acc=[]){if(!n){yield acc;return;}for(let i=m;i<=n;i++)yield* partitions(n-i,i,[...acc,i]);}
function spectrum(n){
 const N=n*(n-1)/2,den=fact(n),t=Array(N+1).fill(0n);
 for(const p of partitions(n)){
  let z=1n;const mult=new Map();
  for(const x of p){z*=BigInt(x);mult.set(x,(mult.get(x)||0)+1);}
  for(const x of mult.values())z*=fact(x);
  const f=Array(N+1).fill(0n);f[0]=den/z;let deg=0;
  const add=(l,sign)=>{for(let k=deg;k>=0;k--)f[k+l]+=sign*f[k];deg+=l;};
  for(let i=0;i<p.length;i++){
   const a=p[i];for(let k=0;k<Math.floor((a-1)/2);k++)add(a,1n);
   if(a%2===0)add(a/2,-1n);
   for(let j=0;j<i;j++){const b=p[j],c=gcd(a,b);for(let k=0;k<c;k++)add(a*b/c,1n);}
  }
  for(let i=0;i<=N;i++)t[i]+=f[i];
 }
 return t.map(x=>{ok(x%den===0n&&x>=0n,'integral nonnegative coefficient');return x/den;});
}

let checks=0;
for(let n=4;n<=16;n++){
 const t=spectrum(n),M=t.length-1,h=Math.floor(n/2);
 const end=t.findLastIndex(v=>v>0n),odd=t.findLastIndex((v,k)=>k%2&&v>0n);
 const want=n===4?3:n===5?5:n%2?h+3:h+1;
 const count=n===4||n===5?1:n===7?6:n%2?10:2;
 ok(M-end===h&&t[end]===1n&&end%2===0,"even bottom");
 ok(M-odd===want&&t[odd]===BigInt(count),"odd bottom");
 if(n>=7)ok(t[5]===6n,"second positive");
 if(n>=4)ok(t[3]===1n,"first odd");
 for(let l=1;l<=12;l++){
   const A=t.reduce((a,v,k)=>a+(k%2?2n*v*BigInt(M-2*k)**BigInt(l):0n),0n);
   if(n<8)continue;
   const a=A-2n*BigInt(M-6)**BigInt(l)-12n*BigInt(M-10)**BigInt(l)-
    (n===8?4n*BigInt(10-M)**BigInt(l):0n);
   const b=2n*t.reduce((a,v)=>a+v,0n)*BigInt(M-(n===8?14:12))**BigInt(l);
   ok(a>=-b&&a<=b,"controlled remainder");checks++;
 }
}
console.log(checks);
```
