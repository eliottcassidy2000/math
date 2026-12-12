# One truthful interpolation read repairs a damaged prime-palette stack

A signed finite-difference phase over F_q, of characteristic p, has length pL with L a power of p and order k=aL+b, 0≤b<L. Suppose **1≤a≤p−2**. For one adversarial wrong report the exact fixed cost is **L(a+2)**. If the coefficient code C(L,b) has distance at least three, the exact adaptive cost is only **L(a+1)+1**. In particular the adaptive theorem holds for b=0, or for 0<b<L−L/p. This covers, for example, a 27-slot ternary phase of order 13: **19 adaptive reads, 27 fixed**. The statements apply over every extension of the prime field.

There is also a separate formula near the top order, for arbitrary numbers of wrong and missing reports. Neither result concerns the physical prime-gap restrictions.

## The stack coefficients are actual polynomials

For positions i+jL, 0≤i<L and 0≤j<p, the [prime-palette stack decomposition](https://github.com/eliottcassidy2000/math/commit/50f73a234432d35a892ad321716223b33132efb0) gives a polynomial F_i(j) of degree at most a in j. The coefficient vector of j^a lies in C(L,b), and all lower coefficients may be chosen independently. In the Pascal basis this follows by splitting the binomial index dL+e: modulo p its value at i+jL is binomial(j,d)·binomial(i,e). For d<a all e are allowed; at d=a only 0≤e<b are allowed. Conversion to usual leading coefficients scales by the common nonzero a! inverse.

If b<L, any nonzero word of C(L,b) has weight at least two, since its polynomial has the factor T−1. It has distance at least three when b<L−L/p: the modulus (T−1)^(L−b) has exponent >L/p and its normalized singleton columns are pairwise different. Indeed (1+u)^j−1 has initial degree p^v_p(j), so two columns at indices i,j collide precisely when their difference is divisible by the first p-power at least L−b. The singleton column has constant coefficient one, so rescaling cannot introduce another collision. For b=0 the coefficient code is the zero code and singleton correction is immediate.

## Fixed one-error cost

The subcode supported in just one stack with leading coefficient zero consists of all polynomials of degree at most a−1 there. Recovering it after one lie requires at least a+2 reports in that stack: deleting any two report coordinates must leave an injective read on an a-dimensional space. This lower bound applies even with repeated reads. Take a+2 distinct samples in each stack. If the leading vector of a nonzero difference is zero, a nonzero affected stack of degree ≤a−1 differs at three or more reads. If its leading vector is nonzero, at least two stacks are affected, each differing at two or more reads. That proves the fixed minimum without any outer distance-three hypothesis.

## Adaptive one-error cost

Read a+1 distinct sites in each stack and interpolate reported polynomials P_i. A wrong value at an interpolation point necessarily changes the leading coefficient in its stack. Hence the reported leading vector is either legal (no error) or one symbol away from the coefficient code. Under distance at least three the corrected coefficient and damaged stack are unique, and the one lie is already spent.

Let Δ be the reported leading coefficient minus the correct one in that stack, and let t_j be its a+1 original sample arguments. If its wrong reply was at t_j, the candidate true polynomial is
```
P_i(X) − Δ ∏_{l ≠ j}(X−t_l).
```
At a fresh argument u, these a+1 predictions are all distinct: their correction terms are a common nonzero numerator divided by the different denominators u−t_j. One truthful read therefore locates the error. A fresh u exists because a≤p−2.

For the lower bound, on a truthful zero transcript every stack must get at least a+1 reads. Otherwise the map on its a-dimensional lower-only space cannot have minimum distance two, and some nonzero alternative can imitate the complete transcript using one lie. If a procedure tried to stop within L(a+1) reads, then every stack has exactly a+1. In the stack containing the last query, the local read is a dimension-a code of length a+1 and distance at least two. Its parity check has no zero entry. Accordingly there is a local word whose only two nonzero reports occur at the last query and at any chosen earlier query of that same stack. Replace the last zero reply by the corresponding nonzero value. Both this word and zero can produce the altered transcript with one lie. No queries remain, which proves the extra one is necessary for unrestricted adaptivity.

## Near the top: exact weighted class budgets

This is the characteristic-p version of [the binary residue-class argument](https://github.com/eliottcassidy2000/math/commit/bd63cc864a75cefcf95628847062a7a2539302ad). Reduce the word to its effective period M, the smallest p-power at least k; the code indeed repeats at M because (S−1)^M=S^M−1. Suppose 0<r=M−k≤M/p and let h be the first p-power at least r and J=M/h. Then:
```
one lie, adaptive = M+J−1;
e lies and f erased reports, fixed,
d=2e+f+1≥2: h [ floor(d/2)+(J−1)ceil(d/2) ].
```
Add f to the adaptive one-lie number for f flagged erasures. The repeated-root syndrome has exactly the residue classes modulo h as its singleton fibers; all columns have constant coefficient one. Summing within classes gives the quotient code of length h, where any nonzero difference occupies ≥3 classes. Inside one class, any pair may be changed by +v and −v. Thus every pair of multiplicities must sum to d, giving the displayed class-wise budget. Put floor(d/2) on one slot per class and ceil(d/2) on all others. A difference changing class sums weighs at least 3 floor(d/2)≥d, whereas a difference preserving them changes some pair and also weighs ≥d.

The adaptive upper reads all M and decodes the amplitude and class of the one error from the syndrome; at most J−1 truthful retries identify its position. For the lower bound restrict to the subcode with class sums zero. On a truthful zero branch every pair in each class must have at least two reads between them. Consider the last class to satisfy this. If its last unread site receives its first read, and t sites there have exactly one read, the class has already used at least 2J−t. Change that reply to a nonzero v: zero and all t−1 transfers of v from an earlier singly read site are viable, each having spent its one lie. Each subsequent coordinate isolates at most one candidate, requiring t−1 more. If instead one site stays unread and the final query is the second at another, at least 2J−2 were spent in this class and the changed reply leaves two viable candidates, requiring one more. Other classes already cost at least J each. Flagged erasures add exactly their count by retrying versus having the adversary flag the first reads.

## Replay

The replay covers 238,072 single-error repairs on prime palettes 3, 5, 7, and 11, using local interpolation and literal quotient syndrome columns, and checks 36,026 nonzero Pascal-basis words against the fixed masks. Its all-zero controls extend to arbitrary valid inputs by linearity.

```js

function audit(p,L,a,b){
 const M=p*L, mod=x=>(x%p+p)%p;
 const inv=x=>{for(let y=1;y<p;y++)if(mod(x*y)===1)return y;throw Error('inverse');};
 const cols=Array.from({length:L},()=>Array(L-b).fill(0));
 let v=Array(L-b).fill(0);v[0]=1;
 for(let i=0;i<L;i++){
  cols[i]=v;v=v.map((x,j)=>mod(x+(v[j-1]||0)));
 }
 const dict=new Map();for(let i=0;i<L;i++)for(let n=1;n<p;n++){
  const key=cols[i].map(x=>mod(n*x)).join();if(dict.has(key))throw Error('not correctable');dict.set(key,[i,n]);
 }
 const t=Array.from({length:a+1},(_,i)=>i),u=a+1;
 const prod=(z,j)=>t.reduce((y,x,i)=>i===j?y:mod(y*(z-x)),1);
 let cases=0;
 for(let i=0;i<L;i++)for(let j=0;j<=a;j++)for(let delta=1;delta<p;delta++){
  const slope=mod(delta*inv(prod(t[j],j))),key=cols[i].map(x=>mod(slope*x)).join();
  const [idx,s]=dict.get(key);if(idx!==i||s!==slope)throw Error('stack');
  const reportedFresh=mod(slope*prod(u,j)),r=t.flatMap((_,h)=>mod(reportedFresh-s*prod(u,h))===0?[h]:[]);
  if(r.length!==1||r[0]!==j)throw Error('slot');
  cases++;
 }
 return cases;
}
let count=0;
for(const p of [3,5,7,11])for(const L of [1,p,p*p])for(let a=1;a<=p-2;a++){
 for(const b of new Set([0,Math.floor(L/2),L>1?L-L/p-1:0]))if(b===0||b<L-L/p)count+=audit(p,L,a,b);
}
function brute(p,L,a,b){
 const M=p*L,k=a*L+b,samples=[];
 for(let i=0;i<L;i++)for(let j=0;j<a+2;j++)samples.push(i+j*L);
 const B=Array.from({length:M},()=>Array(k).fill(0));B[0][0]=1;
 for(let i=1;i<M;i++)for(let j=0;j<k;j++)B[i][j]=(B[i-1][j]+(B[i-1][j-1]||0))%p;
 let min=Infinity;
 for(let x=1;x<p**k;x++){
  const z=Array.from({length:k},(_,i)=>Math.floor(x/p**i)%p);
  let w=0;for(const s of samples){const u=B[s].reduce((y,w,i)=>y+w*z[i],0)%p;w+=+(u!==0);}
  min=Math.min(min,w);
 }
 if(min!==3)throw Error([p,L,a,b,min]);return p**k-1;
}
let words=0;for(const t of [[3,3,1,0],[3,3,1,1],[3,3,1,2],[5,5,1,0],[5,5,1,1],[5,1,3,0],[7,1,5,0]])words+=brute(...t);
console.log({oneLieControls:count,weightedDistanceWords:words});
```
