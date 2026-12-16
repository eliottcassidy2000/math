# Exact gap heights for adjacent and shared-start 64-gap Pascal blocks

[Hadamard's independent-start minimum is 215040](https://github.com/eliottcassidy2000/math/blob/31572beca74d54235ed58847438fe13b5838089d/research/gilbreath-one-mark-simultaneous-wheel-physical-gap-height.md). Keeping the same positive gaps, here are the exact results for the two other notions of coupling. Each block has eight periods of eight gaps, with the same marked offset in each period. F is the filler and a,b are distinct marks. Admissibility means the **union** of positions must omit a residue at every prime.

| How the starts are coupled | Least largest gap | Witness (F,a,b; zero-based mark offset) |
|---|---:|---|
| Concatenate the blocks at a shared vertex | **1,981,980** | (1,981,980, 438,270, 1,727,040; 0) |
| Replay both blocks from the same start | **2,252,250** | (930,930, 1,631,070, 2,252,250; 1) |

Neither minimizing witness works in the other model. For instance the adjacent optimum at offset zero, replayed from the same start, fills residues mod 11,23,43,61. The shared-start optimum, concatenated in its listed order, fills residues mod 17,23,43,47,53. This is consistent with [the exact single-prime saturation distinction](https://github.com/eliottcassidy2000/math/blob/3c5d02b60cf6fe8c89322ec6bbacf294cdff114e/research/gilbreath-pascal-one-mark-shared-start-and-saturation-rigidity.md); global common-height minima need not be ordered the way one might expect from a single local threshold.

The adjacent minimum has exactly eight ordered witnesses: the listed a,b order works at offsets 0,1,2,3, and the reversed order works at offsets 4,5,6,7 (reflection reverses both block order and marked offset). The shared-start minimum has exactly one unordered witness. The adjacent height is forced already through prime 61. The shared-start height rises as follows; a bound certified through a prime stays valid at all intermediate nonprime cutoffs.

| First cutoff for this plateau | Shared-start minimum largest gap |
|---:|---:|
| 61 | 881,790 |
| 71 | 1,673,280 |
| 89 | 2,252,250 |

## Exhaustive bounds with exact physical labels

For every valid pair the sites at primes 2,3,5,7 force F,a,b to be multiples of 210, by the local complete-run obstruction and the nine returns when F=0. Work in these scaled units, invertible at all later primes. At 11 and 13 the local run constraint requires either p|F or a≡b≡−7F mod p, so an allowed mark list begins with exact residues mod 143. For each scaled F, a table for p≤65 stores which of the eight offsets permit each mark *individually*. This is only a safe prefilter: if the combined tape misses a residue, so does each block up to translation. Test every pair passing the shared offset prefilter, in both block orders for concatenation, and once for shared start. The full test uses endpoint-inclusive site sets for primes through 129; beyond 129 there are too few sites to fill any wheel. For the same-start test reset the position, not the visited set, between the blocks. Since the finite search is bounded by verified witnesses, testing all pairs through the stated heights proves both the minima and the complete minimizer lists.

Here is a direct replay for both heights. It enumerates 730 prefiltered unordered mark/offset candidates through 9438 scaled units for concatenation and 1130 through 10725 for shared-start. Every congruence uses original integer gap values, up to multiplication by the unit 210 on the corresponding residue wheel.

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
const a=census(9438,false),b=census(10725,true);
const want=Array.from({length:8},(_,j)=>j<4?[9438,2087,8224,j]:[9438,8224,2087,j]);
if(JSON.stringify(a.witnesses)!==JSON.stringify(want)||JSON.stringify(b.witnesses)!=="[[4433,7767,10725,1]]"||
 JSON.stringify(a.plateaus)!=="[[61,9438]]"||JSON.stringify(b.plateaus)!=="[[61,4199],[71,7968],[89,10725]]")throw Error("cutoffs, minima or minimizers");
console.log(a,b);
```

This is an exact admissibility and physical gap-height result. It does not enforce that any omitted interior sites are composite or that any protected sites are prime; no consecutive-prime realization or Gilbreath proof follows.
