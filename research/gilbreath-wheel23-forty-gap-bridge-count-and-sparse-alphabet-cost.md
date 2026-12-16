# Twelve geometric bridges, but 43,927 forty-gaps for a sparse 23-wheel alphabet

The [sharp cap-40 wheel](https://github.com/eliottcassidy2000/math/blob/7e89559efea56417b581b9bc236c340410919622/research/gilbreath-23-wheel-cap-forty-and-six-extra-gaps.md) exhibits a six-addition alphabet {6,12,24,30,32,36,38,40} and a one-turn return from the marked phase. Here is the exact frequency cost of the longest jump. Normalize by two so the modulus is W=111,546,435 and the longest step is 20.

* With **all** even gaps up to 40 allowed, there are exactly **12 forced 40-gaps per turn**, and a path meets this lower bound.
* At the given marked phase with the **eight-letter alphabet**, the exact minimum is **43,927** occurrences of gap 40 per turn. Among paths attaining that minimum, the shortest has **7,401,629** gaps including the first 6, not the preliminary 4.

The discrepancy is a route constraint, not 43,927 long runs of forbidden residues. The sparse result is for the stated alphabet and the stated marked start, not a minimum over every cap-40 alphabet or entrance phase.

## The 12 forced locations without scanning the primorial

A fully forced bridge has allowed endpoints at x,x+20 and all offsets 1,...,19 forbidden. First choose x modulo 3·5·7·11·13 = 15,015. Filter endpoints and form the set of uncovered interior offsets. The remaining primes 17,19,23 can cover at most four offsets in total; four requires a pair separated by 17. Exactly two small-wheel phases pass this filter: x=6407 leaves {9,11,14}, and x=8588 leaves {6,9,11}. Every assignment of these three holes bijectively to 17,19,23 works by CRT, with no collision with an endpoint. This gives 2·3!=12 distinct bridges. At cap 40 each such gap forces the exact edge between its two allowed endpoints. When every even size up to 40 is available, following consecutive surviving sites achieves precisely these bridges, and the marked first step 6 at normalized start 61 skips no forced bridge.

## The marked sparse optimum

The one-turn walk is increasing, so the dynamic program at offset x reads only the preceding 20 offsets. From source 61, initialize only offset 3 (the first gap 6); ignore all wheel-forbidden sites. For each eligible predecessor with gap d, charge one 40-use if d=20 and one step always. Lexicographic minimization gives exactly the two quantities reported at offset W. A ring buffer of 32 holds all active offsets. The packing radix 2^27 exceeds W, so the two counts cannot interfere.

## Exact replay

```js
const P=[3,5,7,11,13], phases=[];
for(let x=0;x<15015;x++){
 if(P.some(p=>x%p===0||(x+20)%p===0))continue;
 const h=Array.from({length:19},(_,i)=>i+1).filter(i=>P.every(p=>(x+i)%p));
 if(h.length<=3||(h.length===4&&h.some(i=>h.includes(i+17))))phases.push([x,h]);
}
if(JSON.stringify(phases)!=="[[6407,[9,11,14]],[8588,[6,9,11]]]")throw Error(phases);
function marked(A){
 const W=111546435,U=new Uint8Array(W).fill(1);
 for(const p of [3,5,7,11,13,17,19,23])for(let j=0;j<W;j+=p)U[j]=0;
 if(![59,61,64].every(j=>U[j]))throw Error("marks");
 const B=2**27,S=new Float64Array(32).fill(Infinity); S[3]=1;
 let p=64;
 for(let x=4;x<=W;x++){
   if(++p===W)p=0;
   let best=Infinity;
   if(U[p]) for(const d of A)best=Math.min(best,S[(x-d)&31]+1+(d===20?B:0));
   S[x&31]=best;
 }
 const y=S[W&31]; return [Math.floor(y/B),y%B];
}
const v=marked([3,6,12,15,16,18,19,20]);
if(v.join()!=="43927,7401629")throw Error(v);
```

This prices the legal residue path, not a consecutive-prime construction and not its wall trace.
