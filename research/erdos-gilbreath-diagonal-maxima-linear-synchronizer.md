# One dated boundary pulse erases a whole strip's top height

**Proved for the moving right-edge strip.** The universal 1,2,2,… synchronizer of [Gauss](https://github.com/eliottcassidy2000/math/blob/acafa63adcd8c2194768b30cb9469174899a7ae2/research/gauss-gilbreath-universal-cap-two-synchronizer.md) cools an old suffix of width n and height cap H within **n(H−1)** pushes. This is sharp when n is a power of two. A pulse criterion also applies to actual consecutive-prime continuations without requiring repeated gaps.

## Diagonal erasure

Write the old-dependent moving suffix as x_j(t) for 0≤j<n. The new-only moving boundary is x_(-1)(t)=b(t), and the exact update is
```
x_j(t)=|x_(j-1)(t)−x_j(t-1)|.
```
This is a same-time left parent and a previous-time upper parent. The diagonal coordinate **t+j** decreases by one at either parent, as in the [marked diagonal parity read](https://github.com/eliottcassidy2000/math/blob/631b02c8d10c2169eaaade94fbc732e6b405a7fe/research/erdos-gilbreath-fresh-diagonal-parity-linear-cooling.md); here the read is equality modulo the top height rather than an XOR count.

Suppose a strip is capped at M≥2 at time s, remains so up to t, and b(t) is nonzero modulo M. If x_j(t)=M and t−s≥j+1, start with this one marked cell on its diagonal. In any consecutive interval of a diagonal whose cells are all 0 modulo M, the parents on the preceding diagonal form a consecutive interval and all parent residues are equal: each absolute difference divisible by M makes its two parent residues equal. One child of height M forces an actual parent of height M, since both parents are in [0,M]. Hence every parent residue is 0, with at least one height M to repeat the argument. After j+1 steps the interval contains b(t) by following the left edge, contradiction. The time hypothesis ensures there is no premature initial boundary.

Thus, if the moving boundary is binary, every chosen 1 at least n steps after the last reduction removes one whole height level at once. Pick H−1 such pulses, starting at t≥n, to make the entire old suffix binary. The new-only prefix is exactly the same for any two tapes sharing the continuation; the old suffixes then coincide whenever their original parities match. Conversely a shared push cannot erase a parity mismatch, by the adjacent-XOR inverse. This does not assert that any earlier apex was binary before the merger.

## Sharp on dyadic widths

The append word (1,2,2,…) has b(t)=1, so n(H−1) is sufficient. If n=2^a, initialize the first n−1 cells at 1 and the last at H. For n≥2, the binary predecessor x_(n−2)(t) has a single pulse per period n, at t≡0 mod n. Indeed take the periodic delta word f(t)=1_{n divides t}. Its successive backward differences give the predecessor columns, with their values at t=0 all 1. The (n−1)st backward difference is identically 1 by the all-odd Pascal row of index n−1. These columns therefore solve the same triangular recurrence and initial data. The final height does not cool until its (H−1)st pulse, exactly at n(H−1). For n=1 the recurrence simply subtracts one until binary. Comparing to the all-binary tape with the same original parity also makes this a sharp merger time for this *fixed* word, not a lower bound for adaptive input.

## Actual prime continuation as a control

For the genuine consecutive primes from **1427 to 2153**, the successive new-only apices of the half-gap prefixes are binary for all 100 appended gaps. The moving boundary has a 1 at times **32, 68, and 100**. Thus this actual gap word cools every 32-wide old suffix capped at 4, and merges same-parity pairs, independently of their initial integer heights. The width and cap are hypotheses on the old suffix, not a claim about the entire anchored prime array. The general missing arithmetic input is a uniform source of such marked pulses for the required widths and caps.

```js
const step=(a,b=1)=>a.map(x=>b=Math.abs(b-x));
let checks=0;
for(let H=2;H<=5;H++)for(let n=1;n<=6;n++)for(let s=0;s<(H+1)**n;s++){
 let z=s,a=Array.from({length:n},()=>{const x=z%(H+1);z=Math.floor(z/(H+1));return x;});
 for(let t=0;t<n*(H-1);t++)a=step(a);
 if(a.some(x=>x>1))throw Error('bound');checks++;
}
for(const n of [1,2,4,8,16,32])for(let H=2;H<=20;H++){
 let a=Array(n).fill(1);a[n-1]=H;
 for(let t=1;t<=n*(H-1);t++){
  a=step(a);
  if((a[n-1]<=1)!==(t===n*(H-1)))throw Error('sharpness');
 }
}
const P=[];
for(let p=1427;p<=2153;p++){let ok=true;
 for(let q=2;q*q<=p;q++)if(p%q===0){ok=false;break;}
 if(ok)P.push(p);
}
let edge=[],out=[];
for(let t=1;t<P.length;t++){
 let b=(P[t]-P[t-1])/2;edge=[b,...step(edge,b)];out.push(edge.at(-1));
}
if(out.length!==100||out.some(x=>x>1)||[32,68,100].some(t=>out[t-1]!==1))throw Error('prime tape');
console.log(checks,out.join(''));
```
