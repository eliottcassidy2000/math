# A full rank family behind the cap-two endpoint alias

The [period-four endpoint construction](https://github.com/eliottcassidy2000/math/blob/c255b2f41b2f2abd31d614d0a0d81a03783e6561/research/gilbreath-cap-two-prime-endpoint-alias-and-dyadic-conditional-lift.md) changes just the two ends. Editing every first slot of the motif independently gives an exact row-level loss, not only an ambiguous apex. This is a synthetic same-screen family; the prime interpretation below is conditional.

[A concurrent construction with alternate-block edits](https://github.com/eliottcassidy2000/math/blob/6f6e8b775abf044d77be76dec32a20dc6304b9c6/research/gilbreath-cap-two-many-history-identical-screen-family.md) also produces independent pairs and reduces descendant read cost to restricted Pascal rank. The extra statement here edits **every** block and gives a closed rank and phase formula for **each full descendant row**, including partial terminal phases.

## Construction and phase transfer

Take K≥1 blocks (3−2e_j,1,4,2), with e_j independently in {0,1}. Every raw tape has the same parity. Each raw window of length at least four contains 1,2,4, so its centered gcd is one and its span is three. Let A be the sparse length-(4K−2) binary row whose entry at 4j is e_j and whose other entries are zero. At absolute depth two the actual row is 1+2A. Indeed the triplet (3−2e,1,4) gives 1+2e, and the other three triplet types all give 1, including those crossing a block boundary. Consequently all centered screens from depth three onward are the same {0,2}, independently of the edits; the entire actual row at depth t+2 is 2D^t A for 1≤t≤4K−3, where D is adjacent XOR.

Write t=4s+r with 0≤r<4, and put c=D^s e (a compact row of length q=K−s). The output at index i=4j+a is zero unless b=(−a mod 4) is a submask of r. In an active phase it is twice c_j for a=0 and twice c_(j+1) otherwise. This follows from
```
(1+X)^t = (1+X^4)^s (1+X)^r  over F₂.
```
Among the low-degree powers 0,…,r only exponent b can land on the marked phase. There is no interference among the compact labels.

**Exact number of missing bits.** Every compact label occurs somewhere in the full output. The last output index is 4q−3−r. Phase zero contains all q labels if r≤1, and misses only the last if r≥2; that last label occurs at index 4(q−2)+2 for r=2, or 4(q−2)+1 for r=3. In the latter cases q≥2 because t≤4K−3. Since D^s on K inputs is surjective onto q consecutive outputs (solve successively using its unit extreme coefficient), the fixed parity and centered masks admit all 2^q distinct actual **synthetic** rows in this family. Exactly q extra binary marks are necessary and sufficient to reconstruct this row among the named histories, even with adaptive marks. At t=2, phase zero and phase two are overlapping copies of the two length-(K−1) subwords of e; neither phase alone retains all K bits.

## Conditional realization and replay

For each K, the [odd common scaling and CRT construction](https://github.com/eliottcassidy2000/math/blob/c255b2f41b2f2abd31d614d0a0d81a03783e6561/research/gilbreath-cap-two-prime-endpoint-alias-and-dyadic-conditional-lift.md) applies to these same-length raw tapes without change: choose the common odd scale divisible by the odd primes up to 4K+1, force every omitted integer offset composite with private large moduli, and apply Dickson to the admissible desired prime offsets. Thus conditional on Dickson, all 2^K patterns occur as consecutive-prime half-gap blocks with one common odd scaling, and dividing by that scale gives precisely this rank profile. This makes no claim that unscaled {0,2} screens with arbitrarily wide independent choices occur on actual primes.

Replay checks 461,750 predicted heights through K=9, all edits and all positive relative depths.

```js
function fold(a){return a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
let checks=0;
for(let K=1;K<=9;K++)for(let w=0;w<2**K;w++){
 const eps=Array.from({length:K},(_,j)=>w>>j&1);
 const raw=Array.from({length:4*K},(_,i)=>[3,1,4,2][i%4]-(i%4===0?2*eps[i>>2]:0));
 let a=raw;
 for(let i=0;i<3;i++)a=fold(a);
 for(let t=1;t<=4*K-3;t++){
  const s=t>>2,r=t&3;const c=eps.slice();
  for(let i=0;i<s;i++)for(let j=0;j<K-i-1;j++)c[j]^=c[j+1];
  const counts=Array(K-s).fill(0);
  for(let i=0;i<a.length;i++){
   const b=(-i)&3, j=(i+3)>>2;
   const active=(b&r)===b;
   if(a[i]!==2*(active?c[j]:0))throw Error([K,w,t,i,a,c]);
   if(active)counts[j]++;
   checks++;
  }
  if(counts.some(x=>!x))throw Error([K,w,t,counts]);
  a=fold(a);
 }
}
console.log({checks});
```
