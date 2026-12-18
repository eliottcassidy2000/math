# The strict span-150 boards permit at most 48 interlopers

The [first excluded interloper sizes](https://github.com/eliottcassidy2000/abstract-structures/blob/285125ea5c3f485c1d9286b7a2881f724bd56482/abstract-concepts/gilbreath-strict-span150-prime-interloper-histograms.md) distinguish the two boards even though each allows 62 sites individually. The largest *simultaneously* wheel-admissible pool has size 48 on either board, with 13 maximizers on one and 18 on the other. This is an unconditional upper bound on the number of actual intervening primes in a placement above 37 whose required marks all are prime. It does not assert any placements attain 48 primes.

Use the following half-offset sets:
```
A = [0,5,8,26,114,125,149,150]
B = [0,5,6,29,110,128,149,150].
```
Only odd primes need to be tested on half-offsets; multiply offsets by two for prime windows.

| Required marks | Individually allowed sites | Maximum pool | Number of maximum pools |
|---|---:|---:|---:|
| A | 62 | 48 | 13 |
| B | 62 | 48 | 18 |
| Same extra sites for A and B, separate translations allowed | 58 | 44 | 20 |
| Union of both boards at one translation, with the same extra sites | 58 | 44 | 11 |

In the last two rows an extra site is not in either original mark list. A common translation thus costs no additional sites in a largest pool, but it removes nine largest-pool choices. The last row is a wheel test on a union of marked positions and cannot represent two different consecutive-prime runs at the same start.

## Missing-residue certificate

Filter the candidate sites one at a time. For each prime p and each set of required marks, take every residue not already occupied by the marks. In any passing pool at least one of these residues must stay empty. For each possible choice of empty residue, record the bitmask of individual candidates that must be discarded. A choice of one mask per constraint is sufficient: the complement of their union passes all wheels. Conversely any passing pool is contained in a complement obtained this way. A zero mask discharges the constraint, and no prime above 73 can be filled by these boards even before filtering. Each optimum requires a union of exactly 14 deletions. For example one deletion mask common to all four rows removes
```
20,23,30,45,56,69,78,89,96,99,108,111,113,134.
```
The rest of that row's individual pool is an attaining set. Distinct masks, not distinct empty-residue assignments, give the counts in the table.

## Replay

```js
const A=[0,5,8,26,114,125,149,150], B=[0,5,6,29,110,128,149,150], ps=[];
for(let p=3;p<=73;p+=2)if(!ps.some(d=>p%d===0))ps.push(p);
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const wheel=(a,p)=>{
 const S=new Set(a.map(x=>x%p));
 return Array.from({length:p},(_,i)=>i).filter(x=>!S.has(x));
};
function run(sets) {
 const T=Array.from({length:149},(_,i)=>i+1)
  .filter(x=>sets.every(a=>!a.includes(x)&&ps.every(p=>wheel([...a,x],p).length)));
 const groups=ps.flatMap(p=>sets.map(a=>wheel(a,p).map(r=>
   T.reduce((b,x,i)=>x%p===r ? b|(1n<<BigInt(i)) : b,0n)
 ))).filter(L=>L.every(Boolean));
 const seen=groups.map(()=>new Set()),opts=new Set();
 let best=Infinity;
 function dfs(i,m){
  const v=pop(m);if(v>best)return;
  if(i===groups.length){if(v<best){opts.clear();best=v;}opts.add(m);return;}
  if(seen[i].has(m))return;seen[i].add(m);
  const L=groups[i].map(K=>[m|K,pop(m|K)]).sort((a,b)=>a[1]-b[1]);
  for(const [x,w] of L){
   if(w>best)break;
   if(groups.slice(i+1).some(G=>G.every(y=>pop(x|y)>best)))continue;
   dfs(i+1,x);
  }
 }
 dfs(0,0n);
 return [T.length,T.length-best,opts.size];
}
const r=[[A],[B],[A,B],[[...new Set([...A,...B])]]].map(run);
if(JSON.stringify(r)!=="[[62,48,13],[62,48,18],[58,44,20],[58,44,11]]")throw Error(JSON.stringify(r));
```
The missing-residue optimization supplies only an upper ceiling on extra primes. It does not lower-bound the intervening prime count or settle the existence of a strict consecutive-prime collision.
