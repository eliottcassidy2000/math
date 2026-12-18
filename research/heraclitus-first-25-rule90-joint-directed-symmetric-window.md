# First 25: the optimal consecutive-cell Rule 90 observer on one prepared tape

The [Farey determinant observer](https://github.com/eliottcassidy2000/numerology/blob/a5dba9844ba7c4917baf158d586178cb3962a548/atlas/first-25-farey-determinants-cyclic-rule90-marked-observer.md) distinguishes unit marks g up to sign by a symmetric operator, and all unit marks by a directed operator. Here the observer gets only a short consecutive cell window, **on a single prepared periodic tape**, not the whole operator. The first 25 lengths split cleanly: where the periodic register is nonzero, there is a tape attaining both elementary information bounds at the same origin, **except at 5, 10, 12 and 17**. At 25 the exact joint budget is five directed cells and four symmetric cells, on the same tape.

## Model and lower bounds

Let S be cyclic shift and R=S+S^(-1). The tape T is chosen once in the periodic subspace, independent of g. For each of two possible query modes read a prefix of the output: D_g(T)=(1+S^g)T or R_g(T)=(S^g+S^(-g))T. Denote the two prefix lengths by (d,s). The test must distinguish all unit marks for d and all marks modulo sign for s. This is a joint probe-design question; it does not assert that the symmetric mode can recover a sign. For n having odd part >1, simple binary cardinality gives d≥ceil(log2 φ(n)) and s≥ceil(log2(φ(n)/2)). On powers of two the stabilized tape is zero, so there is only one effective output and the lost distinctions cannot be read.

Given n and an input seed, apply R ^ ceil((n&−n)/2) to get T. This enumerates the entire periodic subspace as the seed ranges over all binary words, since the transient dies at that exponent and R is invertible on the periodic summand. Rotation equivariance lets us fix the common origin; this statement does not cover different origins for the two crops or adaptive cell choices.

At n=24, one seed is 6370197 and the resulting tape is 4532847 in little-endian binary notation. It gives (d,s)=(3,2). At n=25, seed 602276 gives tape 1505562 and (5,4). Relative to the large period jump in the pinned source, this is a small exact jump in the size of a useful observation window.

At the four exceptions the complete sets of componentwise-minimal budgets are:

| n | budgets (d,s) |
|---:|---|
| 5 | (3,1), (2,3) |
| 10 | (3,1), (2,3) |
| 12 | (3,1), (2,3) |
| 17 | (5,3), (4,4) |

These are all-tape exclusions, not failed searches. Each low bound can be reached on its own; the gap comes from asking the same input tape to work in both modes. The [first-25 projective reduction bank](https://github.com/eliottcassidy2000/numerology/blob/4d247a7816695d50ac6d1bd00fb0ffc157c527c8/atlas/first-25-projective-reduction-and-erasure-test.md) also works with named collisions. Here that principle is tested on a shared input rather than a shared bank of moduli.

## Exact replay

The positive certificates are fixed tape seeds. The four exclusions exhaust at most 2^17 seeds each; duplicated periodic tapes are harmless. A prefix length of zero gives one possible readout.

```js
const rows=[[3,1,0,4,3],[6,1,0,46,10],[7,3,2,26,57],[9,3,2,212,450],[11,4,3,598,1415],[13,4,3,518,1295],[14,3,2,633,9678],[15,3,2,11254,16919],[18,3,2,175708,2967],[19,5,4,439300,406027],[20,3,2,265674,603227],[21,4,3,104170,255649],[22,4,3,3205636,3776779],[23,5,4,5444544,1027681],[24,3,2,6370197,4532847],[25,5,4,602276,1505562]];
for(const [n,d,s,seed,tape] of rows){
 const e=n&-n,mask=(1<<n)-1;
 const sh=(x,k)=>k===0?x:((x<<k)&mask)|(x>>>(n-k));
 const r=(x,k)=>sh(x,k)^sh(x,(n-k)%n);
 const gcd=(x,y)=>y?gcd(y,x%y):x;
 let t=seed;for(let j=0;j<Math.ceil(e/2);j++)t=r(t,1);
 const g=Array.from({length:n},(_,i)=>i).filter(i=>gcd(i,n)===1), h=g.filter(i=>i<n-i);
 if(t!==tape||
  new Set(g.map(i=>(t^sh(t,i))&((1<<d)-1))).size!==g.length||
  new Set(h.map(i=>r(t,i)&((1<<s)-1))).size!==h.length)throw Error("witness "+n);
}
function exact(n){
const mask=(1<<n)-1,e=n&-n;const gcd=(x,y)=>y?gcd(y,x%y):x;
const sh=(x,k)=>k===0?x:((x<<k)&mask)|(x>>>(n-k));const move=(x,k)=>sh(x,k)^sh(x,(n-k)%n);
const G=Array.from({length:n},(_,i)=>i).filter(i=>gcd(i,n)===1), H=G.filter(i=>i<n-i);
const d0=Math.ceil(Math.log2(G.length)),s0=Math.ceil(Math.log2(H.length)), witnesses={};
const crop=(v,d)=>v&((1<<d)-1);
for(let seed=0;seed<1<<n;seed++){let t=seed;for(let j=0;j<Math.ceil(e/2);j++)t=move(t,1);
 const a=G.map(g=>t^sh(t,g)),b=H.map(g=>move(t,g));
 let D=d0,S=s0;while(D<n && new Set(a.map(v=>crop(v,D))).size<a.length)D++;
 while(S<n && new Set(b.map(v=>crop(v,S))).size<b.length)S++;
 if(D<n&&S<n&&!witnesses[[D,S]])witnesses[[D,S]]=[seed,t];
}
const keys=Object.keys(witnesses).map(x=>x.split(",").map(Number));
return keys.filter(([d,s])=>!keys.some(([a,b])=>a<=d&&b<=s&&(a<d||b<s))).map(k=>[k,witnesses[k]]);
}
for(const n of [5,10,12,17]){
 const a=exact(n).map(x=>x[0].join(",")).sort().join(";");
 if(a!==(n===17?"4,4;5,3":"2,3;3,1"))throw Error("frontier "+n);
}
```
