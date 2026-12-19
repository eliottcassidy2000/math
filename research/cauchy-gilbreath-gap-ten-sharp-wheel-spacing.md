# Gap ten has a sharp positional cutoff in prime reset windows

[Erdős's cap-eight wheel ceiling](https://github.com/eliottcassidy2000/math/blob/a5156fe2f22fcca36d8f986ba81d9f721c93fbfb/research/gilbreath-cap-eight-sharp-wheel-run-ceiling.md) gives at most 40 consecutive ordinary gaps ≤8 above 19. [The isolated-gap-ten binary reset](https://github.com/eliottcassidy2000/math/blob/fa4e919dcb230e1dc67c1e48cd2855b543e891e2/research/gilbreath-isolated-gap-ten-binary-reset-at-depth-eighteen.md) gives a local folding theorem. The two interact through a new raw-window length bound, with a much weaker isolation hypothesis than the local reset needs.

* **Above 37**, a consecutive prime window with every gap at most ten has at most **74 gaps**. If it has exactly 74, its normalized pattern is one of six, with exactly **13 or 14** occurrences of ten (four patterns and two patterns respectively).
* **Above 19**, if two gaps of ten never occur at index distance less than three, the cap drops to **42 gaps**. Thus a window of 43 or more small gaps above 19 must contain either (10,2,10) or (10,8,10). Adjacent tens are excluded mod 3; for (10,g,10) the initial prime must be 1 mod 3, the next is 2, and the third must again be 1, so g=2 or 8. In particular the one-ten-per-19 condition in the reset theorem never spans more than 42 raw gaps above 19. The spacing-three condition itself does not imply that binary reset.

Both length caps are sharp under Dickson's conjecture. Neither asserts the longest known actual prime window or solves the prime-2 boundary.

## Exact computation with normalized shapes

Start with the first periodic wheel admitting a gap greater than ten (through prime 11). Split at those gaps. A component is now a finite set; translate its minimum to zero. When p is appended, take all p deletions, one for each residue of a possible translate mod p. They are all attainable as wheel translates since the previous modulus is coprime to p. Normalize and deduplicate each resulting subcomponent. Discard spans with fewer than the number of vertices being tested, since deletion cannot increase cardinality or join components.

For the spacing condition each wheel gap of length ten in the interior of a prime window is **forced** as a prime gap. Indeed any actual cap-ten gap spanning that wheel gap must start and end at its two endpoints; spanning any extra length would exceed ten. If two forced tens are too close in the wheel index, their actual indices can only be closer. Therefore a valid prime window must fit into a contiguous subwindow of the wheel having the same spacing restriction, and it is safe to split a current window into its maximal such subwindows at every stage. Given a violation by consecutive seam indices i<h at distance <3, the portion excluding the second seam ends immediately before its far endpoint h, and the next possible portion starts at the far endpoint i of the first seam. This retains every legal subwindow, including overlapping ones.

The final result records distinct *normalized shapes* rather than the number of residues producing them. Exact ledger (maximum vertices / retained normalized shapes):
```
wheel prime       11      13      17      19      23      29      31      37
cap ten            268/1   107/8   94/16   84/12    79/2    77/2    76/4    75/6
spacing ≥3          47/7   45/28  44/108  43/116
```
For cap ten the retained threshold is 75 vertices; for spacing three it is 41. At the last wheel, a maximal-size prime window has to use all the wheel vertices in its interval, so the claimed census applies to any actual extremizer. Two of the six spacing-three wheel maximizers fail a later small-prime admissibility check; four are admissible and all four have just one ten.

## Conditional witnesses with all interlopers forced out

One admissible 75-slot shape:
```
0,6,10,18,24,28,30,34,40,48,58,66,70,76,84,94,96,100,108,114,124,130,138,144,154,160,166,174,178,180,184,186,196,198,208,216,226,234,238,240,244,250,256,264,268,276,286,294,300,304,306,310,318,328,334,340,348,354,364,370,378,388,396,406,408,418,420,424,426,430,436,438,444,448,450
```
One admissible 43-slot shape with a single ten:
```
0,2,12,14,18,20,24,32,38,42,44,48,54,60,62,68,72,80,84,90,98,104,110,114,122,128,132,138,144,150,152,158,164,168,170,174,180,182,188,192,194,198,200
```
For each prime up to the number of slots the replay checks that some residue is missing; larger primes cannot be covered. To force consecutiveness, for every unused offset in the span choose a different prime greater than the span and assign the starting residue so that the unused offset is divisible by its chosen prime. CRT gives a progression satisfying these assignments without killing a named slot. The corresponding finite set of linear forms in the progression parameter stays admissible: primes dividing the modulus kill no named form, and primes not dividing the modulus just permute the residue test. Dickson supplies infinitely many all-prime instances; each interloper is composite at sufficiently large starts. This avoids enumerating the full wheel through the tuple size after sharpness is reached.

## Replay

```js
function check(cap,cut,stop,spacing=19){
 const primes=[];for(let i=2;i<100;i++)if(primes.every(p=>i%p))primes.push(i);
 let P=1,L=[0],C=null,hist=[];
 const isAd=A=>primes.every(p=>p>A.length||new Set(A.map(a=>a%p)).size<p);
 const keep=(A,M)=>{let start=0,last=-Infinity;
 const add=(l,r)=>{if(r-l>=cut){const B=A.slice(l,r).map(x=>x-A[l]);M.set(B.join(","),B);}};
 for(let i=1;i<A.length;i++)if(A[i]-A[i-1]===10){
   if(i-last<spacing){add(start,i);start=last;}last=i;
 }
 add(start,A.length);
};
 const split=(L,M)=>{let A=[];for(const x of L){if(A.length&&x-A.at(-1)>cap){keep(A,M);A=[];}A.push(x);}keep(A,M);};
 for(const p of primes.filter(p=>p<=stop)){
  const M=new Map();
  if(C===null){
   L=Array.from({length:p},(_,k)=>L.map(x=>x+k*P).filter(x=>x%p)).flat();P*=p;
   const pivot=L.findIndex((x,i)=> (i?x-L[i-1]:x+P-L.at(-1))>cap);if(pivot<0)continue;
   split([...L.slice(pivot),...L.slice(0,pivot).map(x=>x+P)],M);
  }else for(const A of C)for(let k=0;k<p;k++)split(A.filter(a=>(a+k)%p),M);
  C=[...M.values()];hist.push([p,C.reduce((m,a)=>Math.max(m,a.length),0),C.length]); 
 }
 const max=hist.at(-1)[1], maximal=C.filter(A=>A.length===max),good=maximal.filter(isAd);
 const capFreq={};for(const A of good){const n=A.filter((x,i)=>i&&x-A[i-1]===cap).length;capFreq[n]=(capFreq[n]??0)+1;}
 return {cap,hist,all:maximal.length,good:good.length,capFreq,witness:good[0]};
}
console.log(check(10,75,37,0));
console.log(check(10,41,19,3));
```
