# The 16-cell positive cap-nine extremizer has unique minimum span 172

[The positive cap-nine wheel theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/2619510b500b62e7ba27eac1cf266711d4d160e2/abstract-concepts/gilbreath-positive-depth-two-cap-nine-sharp-wheel.md) lowers the largest admissible depth-two run of **strictly positive multiples of three** from the zero-inclusive 125 to 16. Here is a separate optimization of *span*, plus a longer actual-prime scan.

Among admissible half-gap paths with 16 output cells, the minimum physical span is **172**, and its gap word is unique up to reversal:
```
9,2,1,5,4,8,1,5,4,8,7,3,2,6,7,3,2,9
```
The first-difference row uses 1,4,7 with no repetition in consecutive cells; the sixteen output cells are 3 or 6. Its 19 chosen sites omit some residue at every prime through 19 by direct checking, and no larger prime modulus can be filled by 19 sites. As in the cited positive theorem, a separate CRT divisor for every skipped odd site preserves admissibility; Dickson would realize the word on consecutive primes. We do not have such a realization.

## Lexicographic transfer on the period-105 wheel

Work in half-offsets. For any admissible shape, CRT translates the forbidden residues at 3,5,7 simultaneously to zero. A path in the units of the 105 wheel thus retains all possible admissible shapes, even if the wheel wraps. If all depth-two entries are positive multiples of three, the first differences have a common residue r and any consecutive two must be unequal. Use state (x,g,d) of current wheel residue, last gap and last absolute first difference. The edge with next gap h carries span cost h; it exists when x+h is a unit, |h−g|≡r and |h−g|≠d. Start after two valid gaps.

Maximize length first, then minimize total span, retaining all ties. The graph reachable from these starts is acyclic, checked by a recursion back-edge guard. Each following gap uses only this state, and spans add exactly. Consequently the three pairs (largest gap count, least half-span at that count) in the wheel are **(18,108), (18,86), (5,21)**. Only the second residue can achieve 18 gaps in half-span 86, with only the displayed word even before the larger primes are imposed. An independent full cycle scan through prime 19 gives the same global minimum; on residue zero it raises that residue's shortest 18-gap span from half-span 108 to 111.

```js
const W=105, u=x=>x%W, ok=x=>x%3!==0&&x%5!==0&&x%7!==0;
function solveBand(r){
 const mem=new Map(), seen=new Set(), roots=[];
 function V(x,g,d){const key=100*x+10*g+d;if(mem.has(key))return mem.get(key);if(seen.has(key))throw Error("cycle");seen.add(key);
 let best=[0,0,[]];
 for(let j=1;j<=9;j++){const z=u(x+j),D=Math.abs(j-g);if(!ok(z)||D===d||D%3!==r)continue;
  const [k,s]=V(z,j,D),score=[k+1,s+j];
  if(score[0]>best[0]||(score[0]===best[0]&&score[1]<best[1]))best=[...score,[j]];
  else if(score[0]===best[0]&&score[1]===best[1])best[2].push(j);
 } seen.delete(key);mem.set(key,best);return best;}
 let hi=0, low=Infinity;
 for(let x=0;x<W;x++)if(ok(x))for(let e=1;e<=9;e++)if(ok(u(x+e)))for(let g=1;g<=9;g++){
  const d=Math.abs(e-g),y=u(x+e+g);if(d%3!==r||!ok(y))continue;const [k,s]=V(y,g,d),len=k+2,span=s+e+g;
  if(len>hi||(len===hi&&span<low)){hi=len;low=span;roots.length=0;}if(len===hi&&span===low)roots.push([y,e,g,d]);
 }
 const words=new Set();function walk(x,g,d,seq){const [k,s,choices]=V(x,g,d);if(!k){const a=seq.join(),b=[...seq].reverse().join();words.add(a<b?a:b);return}
 for(const h of choices)walk(u(x+h),h,Math.abs(h-g),[...seq,h]);}
 for(const [y,e,g,d] of roots)walk(y,g,d,[e,g]);
 return [hi,low,mem.size,[...words].sort()];
}
const A=[0,1,2].map(solveBand);
const win="9,2,1,5,4,8,1,5,4,8,7,3,2,6,7,3,2,9";
if(JSON.stringify(A.map(x=>x.slice(0,3)))!=="[[18,108,148],[18,86,278],[5,21,224]]"||A[1][3].join("|")!==win)throw Error("certificate");
const D=[0];for(const g of win.split(",").map(Number))D.push(D.at(-1)+2*g);
if(D.at(-1)!==172)throw Error("span");
for(const p of [2,3,5,7,11,13,17,19])if(new Set(D.map(x=>x%p)).size===p)throw Error("inadmissible");
```

## Actual primes through 100 million

An additional complete sieve finds a positive run of **eight** at the following eleven consecutive primes, improving the previously reported seven through 50 million:
```
75824843,75824849,75824857,75824873,75824887,75824893,
75824897,75824909,75824923,75824929,75824933
```
The half-gaps are 3,4,8,7,3,2,6,7,3,2 and all eight depth-two outputs are exactly 3. Trial division of every odd number in that closed interval independently recovers exactly these eleven primes. The sieve iterates the primes in increasing order, terminating the running count when any of the three gaps exceeds nine or the depth-two value is zero or is nonzero mod 3:

```js
const N=100_000_000, sie=new Uint8Array((N>>1)+1);
for(let d=3;d*d<=N;d+=2)if(!sie[d>>1])for(let s=d*d;s<=N;s+=2*d)sie[s>>1]=1;
let prev=3, g=0, v=0, good=false, run=0, best=0, hit=0;
for(let p=5;p<=N;p+=2)if(!sie[p>>1]){
 const h=(p-prev)/2,d=Math.abs(h-g),a=Math.abs(d-v);
 run=(good&&h<=9&&a>0&&a%3===0)?run+1:0;
 good=(g>0&&g<=9&&h<=9); g=h;v=d;prev=p;
 if(run>best){best=run;hit=p}
}
if(best!==8||hit!==75824933)throw Error("record");
```

This concerns interior prime windows under a fixed gap cap, not the left-wall conjecture.
