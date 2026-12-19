# Three gaps of ten: the sharp admissible binary reset is row 26

This takes the [two-ten row-24 reset](https://github.com/eliottcassidy2000/math/blob/526f41b68f09fa01a4e28b995b00b871318295f3/research/weil-gilbreath-two-gap-tens-binary-reset-depth-24.md) to three tens. For any 27 consecutive prime gaps above 17, all at most ten and with at most three gaps equal to ten, the half-gap apex after 26 folds is binary. Consequently in any prime window satisfying this cap in each such subwindow, all rows at depth 26 and beyond are exactly Pascal XOR. This concerns the interior half-gap array, not the leading prime-2 boundary.

**Two stages.** Row two is capped at three, by the [maximal cone and mod-three rule](https://github.com/eliottcassidy2000/math/blob/8204e64c2230458b9fe6e8bbd5622baf29a3615e/research/littlewood-gilbreath-extreme-driver-cones-prime-wheel.md) applied to top entries 1 through 5: reaching four forces an alternating 1,5 cone, which vanishes at row two. A maximum H at a later apex of a capped row requires every top entry of its ancestor interval to be either zero or H. This follows inductively: adjacent ancestor pairs with difference zero or H either agree or are opposite extremes; the required nonzero cell supplies one extreme and the others propagate across shared entries.

* Scan cones above row two using the wheel through 11 and only keep words with row-two entries 0 or 3. The depth-21 count is 4 by start-residue and word; depth 22 has none. Thus row 22 has height at most two. The half-gap word `43212343215151234512343` has height three at depth 21 and is admissible.
* Above row 22 keep only 0,2 in its ancestor row. At depths 22 through 26 the wheel through 13 gives 98,56,28,12,6 hits counted by start-residue and word. After all-prime filtering, the distinct word counts are 78,40,24,10,0. In particular all six row-26 hits cover every residue mod 17. The weaker wheel through 11 would give a row-30 reset instead.
* The depth-25 word `31234321513321515123432333` gives apex two, and its 27 offsets are admissible (only prime moduli up to 27 need checking). Adding CRT guards at unmarked positions makes consecutive-prime realization conditional on Dickson: choose distinct primes larger than the span and force each unmarked position divisible by its guard; no selected offset hits that residue. No actual depth-25 witness is asserted.

Residues can be tracked using the sum of the half-gaps against the odd wheel: multiplication by two is a bijection on its residue classes. Every raw append updates the entire right edge of the triangle; rejecting a forbidden ancestor cell never removes a cone with the requested maximum.

## Replay (Node JavaScript)

```js
function search({limit,k,mode,from,gate,primes}){
 const M=primes.reduce((a,b)=>a*b,1), unit=Array.from({length:M},(_,i)=>primes.every(p=>i%p));
 const E=Array.from({length:limit+1},()=>new Int8Array(limit+1)), W=new Int8Array(limit+1), hits=new Float64Array(limit+1),words=Array.from({length:limit+1},()=>new Set),states=new Float64Array(limit+1);
 function go(d,r,n5){
  if(d===limit)return;
  const A=E[d],B=E[d+1];
  for(let b=1;b<=5;b++){let v=b===5;if(v&&n5===k)continue;let rr=r+b;if(rr>=M)rr-=M;if(!unit[rr])continue;
   B[0]=b;
   for(let j=0;j<d;j++)B[j+1]=Math.abs(B[j]-A[j]);
   if(d>=gate && (mode===3?(B[gate]!==0&&B[gate]!==3):(B[gate]!==0&&B[gate]!==2)))continue;
   W[d]=b;states[d]++;
   if(d>=from&&B[d]===mode){hits[d]++;if(words[d].size<10000)words[d].add(Array.from(W.slice(0,d+1)).join(""));}
   go(d+1,rr,n5+v);
  }
 }
 for(let r=0;r<M;r++)if(unit[r])go(0,r,0);
 return {hits:[...hits],states:[...states],words:words.map(x=>[...x])};
}
const p=[3,5,7,11], hot=search({limit:23,k:3,mode:3,from:14,gate:2,primes:p});
const mild=search({limit:27,k:3,mode:2,from:22,gate:22,primes:[...p,13]});
function bad(w,ps){let a=[0];for(const x of w)a.push(a.at(-1)+2*(+x));return ps.filter(p=>new Set(a.map(x=>x%p)).size===p);}
if(hot.hits[22]!==0||bad("43212343215151234512343",[...p,13,17,19,23]).length)throw Error("height three");
if(JSON.stringify(mild.hits.slice(22,27))!=="[98,56,28,12,6]")throw Error("wheel counts");
const survivors=mild.words.map(W=>W.filter(w=>!bad(w,[17,19,23,29]).length));
if(JSON.stringify(survivors.slice(22,27).map(x=>x.length))!=="[78,40,24,10,0]")throw Error("all-wheel counts");
console.log({heightThree:hot.hits.slice(14,23),heightTwo:mild.hits.slice(22,27),allPrimeModuli:survivors.slice(22,27).map(x=>x.length),firstSharpWord:survivors[25][0]});
```
