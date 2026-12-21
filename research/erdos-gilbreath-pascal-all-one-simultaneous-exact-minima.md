# One Pascal trajectory attains every all-one lift minimum at once

For an old binary word of L ones and any j≥1, the minimum possible weight of a binary word y of length n=L+j satisfying Δ^j y=1^L is exactly
```
#{ 0≤i<L+j : (i & j)=j }.
```
The canonical minimizer is the truncated Pascal column y_j(i)=binom(i,j) mod 2, obtained by taking its first j bits zero. It is optimal for **every finite L**, including L shorter than the omitted-check count. Pascal's identity gives Δy_(j+1)=y_j, so the minimizers come from **one consistent trajectory at all layers**, not a separate minimization at every j. In the right-edge update this is realized by repeatedly setting the newest first difference to zero. The claim is about the binary model, not a trajectory asserted for consecutive primes.

This extends the [weighted all-one valuation law](https://github.com/eliottcassidy2000/math/blob/a69d9dd5607219ab4f551134063e5cf97bad4298/research/lagrange-gilbreath-pascal-all-one-lifts-exact-weighted-dyadic-minor.md) and identifies a single closed-form optimizer; compare [the exact general syndrome method](https://github.com/eliottcassidy2000/math/blob/508c168ac17de4096facc96c2d4a1c45342f36f7/research/riemann-gilbreath-pascal-lift-exact-syndrome-mass.md) and [the fast arbitrary phase recursion](https://github.com/eliottcassidy2000/math/blob/84e1725f5210fa76e3d160ce8b5b56ecb39a0927/research/shannon-gilbreath-all-pascal-phase-minplus-32-step-rectangles.md).

## Every prefix has the same optimizer

For dyadic j the stencil is two taps, with separation j, and the all-one constraints force alternation on each chain. Begin every chain at zero to minimize its mass for both even and odd chain lengths. This gives exactly the indicator of the j bit of i.

Otherwise let q be the next dyadic integer above j and b=q−j>0. Applying Δ^b to the constant output gives Δ^q y=0 on the range where it is defined, so y is the prefix of a q-periodic phase. If L<b, extend the prefix to a whole q-phase by choosing the missing bits successively so that the first b output entries are one. The newest bit in each equation has coefficient one, so this extension is always possible without changing the given prefix. In either case, for the phase extended periodically the first b output entries determine the entire output: the q-periodic error satisfies Δ^b=0, a monic recurrence. Hence all cyclic output entries are one.

Over F₂, write the phase as a polynomial modulo (1+X)^q. The cyclic Δ^j multiplies by (1+X)^j times a unit and the constant-one output has valuation q−1. Thus the phase has exact valuation v=q−j−1. Give phase index i the weight equal to its number of occurrences in the prefix of length n. These weights are nonincreasing.

Split a phase polynomial into A+X^(q/2)B. If v<q/2, its valuation equals that of A+B. A one in A+B has two ways to occur, and because the weights decrease, placing it in the upper half never costs more. For zero in A+B, use zero in both halves. If v≥q/2, the halves must coincide and the smaller polynomial has valuation v−q/2, with paired weights added. In each case the new weights are again nonincreasing. Iterating from the high bit of v to the low bit shows an optimal support: for every 0 bit of v choose index bit 1, and for every 1 bit of v retain both choices. The 0 bits of v are precisely the 1 bits of j inside the q-phase. Lucas parity now gives the stated Pascal column.

In particular, each full period has density 2^(−popcount(j)). There is therefore no universal improvement to the tap-count mass factor on long binary words, **even if one asks for one trajectory that simultaneously witnesses the sharp loss at every layer**. For finite L, a digit-ranking count computes the exact answer directly, without solving min-plus constraints. The distinct question is whether the actual consecutive-prime inputs can follow or recharge such a trajectory.

## Exhaustive small replay
```js
const q2=n=>{let s=1;while(s<n)s*=2;return s;};
const taps=j=>Array.from({length:j+1},(_,r)=>r).filter(r=>(r&j)===r);
function brute(L,j){
 const T=taps(j);let best=Infinity;
 for(let s=0;s<(1<<j);s++){
  const y=Array.from({length:j},(_,r)=>s>>r&1);
  for(let i=0;i<L;i++)y.push(T.reduce((v,r)=>r===j?v:v^y[i+r],1));
  best=Math.min(best,y.reduce((a,b)=>a+b,0));
 }
 return best;
}
function minConst(L,j){
 const q=q2(j),n=L+j;
 if(q===j){
  let s=0;for(let i=0;i<q;i++)s+=Math.floor((Math.floor((n-1-i)/q)+1)/2);
  return s;
 }
 if(L<q-j)throw Error("outside periodic coverage");
 let v=q-j-1;
 let w=Array.from({length:q},(_,i)=>Math.floor((n-1-i)/q)+1);
 while(w.length>1){
  const h=w.length/2, high=v>=h;
  w=Array.from({length:h},(_,i)=>high?w[i]+w[i+h]:Math.min(w[i],w[i+h]));
  if(high)v-=h;
 }
 return w[0];
}

for(let j=1;j<=12;j++)for(let L=1;L<=30;L++){
 let pascal=0;
 for(let i=0;i<L+j;i++)pascal+=+( (i&j)===j );
 if(brute(L,j)!==pascal)throw Error([L,j]);
 if(L>=q2(j)-j&&minConst(L,j)!==pascal)throw Error("weighted phase");
}
```
