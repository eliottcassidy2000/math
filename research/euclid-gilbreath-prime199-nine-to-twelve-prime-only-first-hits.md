# At prime 199, first-hit and terminal thresholds diverge through twelve appends

Extend [Weil's nine-gap literal scan](https://github.com/eliottcassidy2000/math/blob/d4c4c0cb30204ded2ff189feeca5bf09e7a2ea6b/research/weil-gilbreath-199-prime-only-nine-gap-sharp-span-slack.md) and the [bad-fiber calculation](https://github.com/eliottcassidy2000/math/blob/7d6b362a98919e444bbba9c42d543fe342dd7551/research/heraclitus-gilbreath-nine-gap-terminal-quotient-bad-fibers-injective.md). Start with the literal odd-prime prefix through 199, then select k strictly increasing primes, allowing genuine primes to be skipped. The thresholds are exact in this model:

| k | Earliest terminal prime, any bad bottom (tape count) | Earliest terminal prime, last bottom bad (tape count) |
|--:|--:|--:|
| 9 | 293 (1) | 311 (5) |
| 10 | 307 (1) | 313 (3) |
| 11 | 311 (1) | 317 (1) |
| 12 | 313 (1) | 331 (7) |

Subtract 199 and divide by two for the corresponding half-gap span. The unique minimum tape for the any-bottom problem starts 251,257,263,269,271,277,281,283,293 and then appends the next primes 307,311,313 as needed. It inherits an existing first hit. For the last-bottom problem the minimal twelve-prime witness can instead start at 211 and ends at 331: `211,223,227,229,233,239,241,251,263,269,271,331`. Its early behavior should not be conflated with the inherited first hit.

## Failure of the absolute-207 guard at the actual ten-gap endpoint

If one only knows that the ten hypothetical half-gaps are positive and the terminal point is the exact tenth next prime 263, then banning 207 is no longer enough. The vector `(2,18,1,1,1,1,1,1,2,4)` of span 32 gives `(0,1,0,1,0,1,1,0,0,2)` as its bottom list. None of its endpoints is 207 or a multiple of 23, so this also breaks the whole-23 wheel that sufficed for the bounded nine-gap problem. It is not an inherited nine-gap failure: the first nine exits are all binary. Replacing the final 4 by 2 gives a corresponding capped-span failure ending at 259. These two witnesses contain composites and are logically separate from the prime-only table.

## Standalone exact replay

```js
const ps=[];
for(let z=3;z<=331;z+=2)if(!ps.some(q=>q*q<=z&&z%q===0))ps.push(z);
function add(x,e){let a=[x];for(let y of e){x=Math.abs(x-y);a.push(x)}return a;}
const h=ps.indexOf(199);
let E=[];for(let i=1;i<=h;i++)E=add((ps[i]-ps[i-1])/2,E);
let p=ps.slice(h+1),best=Array.from({length:13},()=>[Infinity,Infinity]),hits=Array.from({length:13},()=>[0,0]);
function rec(i,e,old,any,d){
 if(d===12)return;
 for(let j=i;j<p.length;j++){
  let q=p[j],v=add((q-old)/2,e),bad=v.at(-1)>1,also=any||bad,n=d+1;
  if(n>=9)for(let u=0;u<2;u++)if((u?bad:also)&&q<=best[n][u]){
   if(q<best[n][u]){best[n][u]=q;hits[n][u]=0;}hits[n][u]++;
  }
  if(n<12&&q<Math.max(...best.slice(Math.max(9,n+1)).flat()))rec(j+1,v,q,also,n);
 }}
rec(0,E,199,false,0);
if(JSON.stringify(best.slice(9))!=="[[293,311],[307,313],[311,317],[313,331]]")throw Error("thresholds");
if(JSON.stringify(hits.slice(9))!=="[[1,5],[1,3],[1,1],[1,7]]")throw Error("counts");
let e=E,q=199,out=[];
for(let x of [2,18,1,1,1,1,1,1,2,4]){q+=2*x;if(q===207||q%23===0)throw Error("guard");e=add(x,e);out.push(e.at(-1));}
if(q!==263||p[9]!==263||String(out)!=="0,1,0,1,0,1,1,0,0,2")throw Error("pinned witness");
```

The only pruning in the prime-only enumeration is when the current endpoint already reaches every relevant incumbent bound; further endpoints are strictly larger. The table replays altered future tapes, not counterexamples on consecutive primes.
