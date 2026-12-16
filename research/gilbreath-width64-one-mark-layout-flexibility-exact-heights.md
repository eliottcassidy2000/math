# Exact price of a width-64 gap tuple that survives more than one layout

Continue [the separate optima for adjacent and shared-start blocks](https://github.com/eliottcassidy2000/math/blob/29e04ef026ace5db9b17a5ee1e3dc53d599f95bf/research/gilbreath-one-mark-wheel-coupled-start-sharp-heights.md). There are two blocks A and B, each eight repeats of an eight-gap period; both use the same positive filler F and marked offset j. Their marked gaps a and b differ. The new requirement holds the **same tuple (F,a,b,j)** while changing the layout. The starting residue may be chosen separately for each tested layout and prime.

| Layouts the tuple must support | Exact least max(F,a,b) | All minimizers up to the indicated relabeling |
|---|---:|---|
| Common-start replay, and concatenation in at least one order | **3,527,160** | F=3,527,160; ordered marks 652,890 then 3,094,560; j=7 |
| Concatenation in both orders, with no replay condition | **3,527,160** | F=3,527,160; unordered marks 652,890 and 2,909,760; j=2,3,4,5 |
| Common-start replay, and concatenation in both orders | **10,450,440** | F=10,450,440; unordered marks 262,920 and 5,975,970; j=1,2,3,4,5,6 |

The first two rows have the same cost but **disjoint minimizers**. At the first tuple the reverse concatenation fills the wheels at primes 23 and 71. At every second-row minimizer the common-start replay instead fills 13 and 41. Thus there is a real price for flexibility: meeting both earlier budgets does not make the same physical gaps transport across every boundary.

## Why these tests distinguish three quantifiers

Let S_A and S_B be the prefix-sum sites from their own zero starts, including all endpoints, with total increments Δ_A and Δ_B. Test the three site sets
```
S = S_A ∪ S_B
AB = S_A ∪ (Δ_A + S_B)
BA = S_B ∪ (Δ_B + S_A).
```
A required layout needs its own set to omit a residue modulo every prime. Different layouts can omit different residues. The first row is S and (AB or BA) with **one globally chosen order**; the second is AB and BA; the third is all three. None is the stronger test that the *union* of those layouts admit one residue simultaneously. For instance the best first-row tuple fills 13, 37, 41, 47, 71 and 103 in S∪AB, even though S and AB separately pass every wheel. Each individual layout has at most 129 sites, so primes above 129 are automatically irrelevant to the three exact minima.

The exact sieve is a finite integer search, not a primality assumption. Primes 2,3,5,7 force all gaps divisible by 210. Dividing by 210 is invertible for all remaining primes. Primes 11 and 13 constrain the marked gaps exactly as in the independent block test, so candidates can first be generated modulo 143. The bitmask for each mark and prime ≤65 keeps exactly its individually legal offsets. For every surviving mark pair, both order shifts are evaluated independently, and the replay resets positions but does not reset visited residues. Each claimed cap has a feasible tuple; the search exhausts *all* positive inputs through that cap, hence verifies optimality and the minimizer lists.

This gives three admissibility frontiers. It provides neither prime constellations nor a consecutive-prime realization, and does not imply Gilbreath's conjecture.

### Standalone replay (Node.js)

```js

const Ps=[];for(let p=2;p<=129;p++)if(Ps.every(q=>p%q))Ps.push(p);const Q=Ps.filter(p=>p>=11),small=Q.filter(p=>p<=65);
const T={};
for(const p of small){const A=new Uint8Array(p*p);const seen=new Uint16Array(p);let stamp=0;
 for(let f=0;f<p;f++)for(let a=0;a<p;a++)for(let j=0;j<8;j++){
  stamp++;let z=0,n=1;seen[0]=stamp;for(let i=0;i<64&&n<p;i++){z=(z+(i%8===j?a:f))%p;if(seen[z]!==stamp){seen[z]=stamp;n++;}}if(n<p) A[f*p+a]|=1<<j;
 }T[p]=A;}
const cuts=Array.from({length:143},(_,f)=>Array.from({length:143},(_,a)=>a).filter(a=>(f%11===0||(a+7*f)%11===0)&&(f%13===0||(a+7*f)%13===0)));
const seen=new Uint32Array(130);let stamp=0;

function admits(f,a,b,j,shared) {
 for(let p of Q){stamp++;let z=0,n=1;seen[0]=stamp;
  for(let i=0;i<128&&n<p;i++){if(shared&&i===64)z=0;z=(z+(i%8===j?(i<64?a:b):f))%p;if(seen[z]!==stamp){seen[z]=stamp;n++;}}
  if(n===p)return p;
 } return Infinity;
}
function census(H,shared){
 const witnesses=[], cutoffs=Q.filter(p=>p>=61), best=cutoffs.map(()=>Infinity);let tests=0;
 for(let f=1;f<=H;f++){
  const lists=Array.from({length:8},()=>[]),r=cuts[f%143],g=small.map(p=>f%p*p);
  for(let h=0;h<=H;h+=143)for(let t of r){const a=h+t;if(!a||a>H)continue;
   let mask=255;for(let i=0;i<small.length&&mask;i++){const p=small[i];mask&=T[p][g[i]+a%p];}
   for(let j=0;j<8;j++)if(mask>>j&1){
    for(const b of lists[j]){tests++;const u=admits(f,b,a,j,shared),v=shared?0:admits(f,a,b,j,false);if(u===Infinity)witnesses.push([f,b,a,j]);if(v===Infinity)witnesses.push([f,a,b,j]);for(let k=0;k<cutoffs.length&&cutoffs[k]<Math.max(u,v);k++)best[k]=Math.min(best[k],Math.max(f,a));}
    lists[j].push(a);
   }
  }
 }
 return {H,shared,tests,witnesses,plateaus:cutoffs.map((p,i)=>[p,best[i]]).filter((r,i)=>i===0||r[1]!==best[i-1])};
}

const limit=[16796,16796,49764], best=limit.map(x=>x+1),samples=limit.map(()=>[]);
let tested=0;
function put(i,z,row){if(z>limit[i])return;if(z<best[i]){best[i]=z;samples[i]=[];}if(z===best[i])samples[i].push(row);}
for(let f=1;f<=limit[2];f++){
 const lists=Array.from({length:8},()=>[]),r=cuts[f%143],F=small.map(p=>f%p*p);
 for(let h=0;h<=limit[2];h+=143)for(let t of r){
  const a=h+t;if(!a||a>limit[2])continue;
  let mask=255;for(let i=0;i<small.length&&mask;i++){const p=small[i];mask&=T[p][F[i]+a%p];}
  for(let j=0;j<8;j++)if(mask>>j&1){
    for(let b of lists[j]){
     const z=Math.max(a,f);if(z>best[2])continue;tested++;
     const ab=admits(f,b,a,j,false)===Infinity;
     const ba=admits(f,a,b,j,false)===Infinity;
     if(!ab&&!ba)continue;
     const sh=admits(f,b,a,j,true)===Infinity;
     if(sh){if(ab)put(0,z,[f,b,a,j]);if(ba)put(0,z,[f,a,b,j]);}
     if(ab&&ba){put(1,z,[f,b,a,j]);if(sh)put(2,z,[f,b,a,j]);}
    }
    lists[j].push(a);
  }
 }
}
const W=[
 [[16796,3109,14736,7]],
 [2,3,4,5].map(j=>[16796,3109,13856,j]),
 [1,2,3,4,5,6].map(j=>[49764,1252,28457,j])
];
if(best.join()!==limit.join()||JSON.stringify(W)!==JSON.stringify(samples))throw Error(JSON.stringify({best,samples}));

```

Archive parallels: [run-cap source dictionaries](https://github.com/eliottcassidy2000/math/commit/3466dc683b5e101b6808603cf492cb738085edd9), [circulant packing-polynomial diagonals](https://github.com/eliottcassidy2000/math/commit/7b262459fb2cf04905ca789fdef81867c570d796), and [Zsigmondy covering wheels](https://github.com/eliottcassidy2000/math/commit/86376c6dce3b2fdcffb672d3eada11cac227ee59). The shared lesson is to keep the predicate and its position mark before combining individually valid reports, not to identify unrelated wheel constructions.
