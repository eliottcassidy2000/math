# The first reopening of the Gilbreath cap-five edge is a Rule 90 pulse

The [two-deficit calculation](https://github.com/eliottcassidy2000/math/blob/a1861da0cc75848422f9d25f94c4ae2befcc6a1f/research/littlewood-gilbreath-mod3-edge-drive-first-two-deficit-horizons.md) excludes returns to edge value 3 after a drop, since reaching 3 again costs an earlier zero and thus at least three deficit units. At exactly three allowable units, the new return branch has an exact Pascal description.

| Odd wheel | Last length with deficit ≤3 | Last length with an actual drop and return |
|---|---:|---:|
| 105 | **33** | **31** |
| 1155 | **25** | **18** |
| 15015 | **21** | **18** |
| 255255 | **21** | **18** |

The longest words at deficit three are still in the terminal-loss family. The return column counts a drop and a later 3 in the bounded portion starting at fold 2. These are local half-gap statements with cap five.

## The returned patterns are exact Boolean rows

On a return, the zero has already paid the entire budget. The first two edges must be 5 and 4, so the original input starts 5,1. All edges from fold 2 are 3 except for a single zero, say at offset L from fold 2, and the row is read past that zero. From fold 2 every cell lies in [0,3]. If every edge residue is zero mod 3, then every input of that row is zero mod 3: assuming all earlier inputs are divisible, the first new right endpoint enters its edge through one chain of absolute differences, each preserving divisibility by 3 when the other input is divisible. Thus the entire second-fold row, divided by 3, is binary.

Now absolute difference really is XOR, and the inverse diagonal Pascal read over F₂ is its own inverse. For the edge word that is 1 at every offset except L, the second-fold inputs are
```
x_i = [i=0] XOR [L is a bit-subset of i].
```
For example, the constant-one edge inverts to the unit vector at index zero; one removed edge bit adds a translated binomial column. This is the exact Rule 90/absolute-difference dictionary only after verifying the integer divisibility, not just from observing a parity shadow.

The first-fold values start at d_0=4. Because their adjacent differences are 3x_i and they stay in [0,4], the next value is either the same or switches 1↔4. Thus the putative return fixes the entire first-fold difference word; realizability among original gaps 1,…,5 is again a finite walk on (unit position, last gap). Before the zero there are L+2 original gaps with no deficit, so L≤horizon(d=0)−2. Each prescribed noninitial bit-subset pattern is periodic with a power-of-two period, and doubling it also makes the accumulated switch periodic. An empty reachable layer rules out every longer word for that L. For the nonreturning case, run the preceding graph to deficit three and allow up to three terminal dips. There is then no step that catches a later 3, so this covers the complement of the return case.

## Replay of the return column

```js
function run(P,maxL){
 const ok=x=>[3,5,7,11,13,17].every(p=>P%p || x%p),init=[];
 for(let x=0;x<P;x++) if(ok(x)&&ok((x+5)%P)&&ok((x+6)%P))
  init.push(((x+6)%P)*5); // last gap = 1
 let best=0;
 for(let L=0;L<=maxL;L++){
  let layer=new Set(init),i=1,d=4,seen=new Set();
  const period=2**(Math.floor(Math.log2(Math.max(L,1)))+2);
  while(layer.size){
   const b=(i===1?1:0)^(((i-1)&L)===L?1:0);
   if(b) d=5-d;
   const key=(i===1?"initial":i%period)+":"+d+":"+[...layer].sort((a,b)=>a-b).join(",");
   if(seen.has(key)) throw Error("periodic surviving walk");
   seen.add(key);
   const next=new Set();
   for(const v of layer){
    const x=Math.floor(v/5),g=v%5+1;
    for(const j of [g-d,g+d]) if(j>=1&&j<=5&&ok((x+j)%P))
     next.add(((x+j)%P)*5+j-1);
   }
   layer=next; ++i;
  }
  if(i>=L+4) best=Math.max(best,i); // zero and a subsequent 3 both fit
 }
 return best;
}
const out=[[105,30],[1155,20],[15015,19],[255255,19]].map(([p,h])=>run(p,h));
if(String(out)!=="31,18,18,18") throw Error(out);
```

For the first column, in the preceding replay replace the three deficit bounds and the best array for d=0,1,2 by bounds for d=0,1,2,3 (do not change the numerical gap bounds). After the two-gap terminal extension, try one more valid gap, charge its actual edge deficit, and record the length if total loss stays ≤3. The three-dip terminal maxima are 33,25,21,21, already greater than the corresponding return maxima. The proof does not lift a wheel word to consecutive primes.
