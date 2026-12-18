# The depth-three hub needs a unique seven-prime bank

The [global depth-three census](https://github.com/eliottcassidy2000/math/blob/13e0fe85a352c9b949aa7d82cd4e281a6651bc6b/research/gilbreath-hub-global-joint-prime-banks-depth123.md) found that seven primes suffice to select all 14,444 surviving triples from the 108³ physical triples. In fact, **every sufficient bank must contain all seven**. Therefore the minimum bank is unique:
```
107, 127, 131, 137, 151, 163, 167.
```
This is a minimum for reproducing the full *individually permissive* prime-bank projection, not an obstruction for all prime triples or a theorem on actual consecutive primes.

## A private witness for each necessary prime

Number physical words from 0 to 107 using the mixed radix order of the five choice blocks, exactly as in the preceding census. The following triples pass every other individually permissive prime but fail the prime in their row:
```
 p     physical triple
107     0,  6, 2
127     0,102, 0
131    36, 90,19
137     0, 91,73
151    48, 84, 2
163     0, 84, 1
167     0, 90, 0
```
For each prime p, a check on a fixed triple uses its distinct physical endpoint offsets after translations 0, 60060, 120120. Failing p means those offsets cover all residues mod p. Determine which primes are individually permissive by independently checking if *some* start allows at least one complete return at each of the three successive phases. For p>541 there is nothing to test because there are only 541 physical endpoints. Hence each private witness makes its prime necessary even if all remaining individually permissive primes are available. The earlier sufficiency proof then gives uniqueness.

## Replay

Regenerate `blocks` as in the global census. This shorter replay checks the private-witness side by a direct offset calculation, without re-running the large tuple intersection.

```js
let O=[[]];for(const B of blocks)O=O.flatMap(A=>B.map(Q=>[...A,...Q]));
O=O.map(w=>[...new Set(w)]);
const ps=[];for(let p=2;p<=541;p++)if(ps.every(q=>p%q))ps.push(p);
const live=ps.filter(p=>p>=17).filter(p=>{
 const mark=new Uint8Array(p);
 for(const w of O){
  const taken=new Uint8Array(p);
  for(const o of w)taken[(p-o%p)%p]=1;
  for(let r=0;r<p;r++)if(!taken[r])mark[r]=1;
 }
 return mark.some((x,r)=>x&&mark[(r+60060)%p]&&mark[(r+120120)%p]);
});
if(live.length!==73)throw Error('bank');
for(const [p,...ids] of [[107,0,6,2],[127,0,102,0],[131,36,90,19],[137,0,91,73],[151,48,84,2],[163,0,84,1],[167,0,90,0]]){
 const offsets=ids.flatMap((i,j)=>O[i].map(o=>o+60060*j));
 const bad=live.filter(q=>new Set(offsets.map(o=>o%q)).size===q);
 if(bad.join()!==String(p))throw Error('private witness '+p+': '+bad);
}
```
