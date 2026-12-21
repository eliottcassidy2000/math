# The densest independent theta guard menu differs from the additive optimum

Compare [the exact additive density](https://github.com/eliottcassidy2000/math/blob/f1c4aac879f81d9fb51eaf8163bf9fbda75ef0c8/research/shannon-gilbreath-theta-four-guard-densest-additive-menu.md). Keep the same six tapes at phase 271 and the same guard requirements, but choose the six roots' guard residues independently and uniformly. Over all four-prime menus the **unique** maximum is
```
15680/(13·17·23·29)^6,
```
with per-tape counts (4,8,7,7,2,5). The additive winner {13,17,23,31} is second in the independent model, with 12096/(13·17·23·31)^6. This optimizes a modular guard density, not a simultaneous primality probability.

## Finite cutoff

The lower-middle tape forces 17, as in the [sharp four-guard proof](https://github.com/eliottcassidy2000/math/blob/d82b2b9d3871898a9426d3eb6f4c1157496ee3f0/research/hadamard-gilbreath-prime-theta-four-guards-phase-repair.md). Every successful chart must strike all three bottom tapes with every guard, since only 17 can double there. Every guard must also strike the upper-left tape: the only two possible double strikes, 17 and 29, overlap there, so using three or fewer active primes could cover at most four distinct holes.

For any prime p≥41, the sixteen wheel offsets are distinct mod p (all differences are even and at most 78). Thus each particular one-hole strike has one phase and the no-strike safe option has p−16 phases. Fixing all other primes, the density as a function of p is consequently a nonnegative linear combination of (p−16)^(6−a)/p^6 for 4≤a≤6, counting the number a of struck tapes. Each term is strictly decreasing for p≥41: its logarithmic derivative has sign 96−ap, which is negative. Hence it suffices to retain 41,43,47 as representatives of the primes ≥41. This cutoff does not assume additive placement.

## Replay

For each tape and prime compile its safe phases by the subset of holes struck. Update the 32 possible coverage masks by OR convolution. The full-coverage entry is the count for that tape; independence multiplies the six counts. The following gives the exact comparison using integer cross multiplication:
```js
const W=[0,6,10,12,18,22,28,36,40,42,46,52,60,66,76,78];
const A=['3263453436','3263615436','3263435436','5423453436',
         '5423615436','5423435436'].map(w=>{
 let P=[0];for(let z of w)P.push(P.at(-1)+2*+z);
 return {P,H:W.filter(x=>!P.includes(x))};
});
function count({P,H},menu){
 let D=Array(32).fill(0n);D[0]=1n;
 for(let p of menu){
  let C=Array(32).fill(0n);
  for(let r=0;r<p;r++)if(P.every(x=>(x+r)%p))
   C[H.reduce((s,x,i)=>s|((x+r)%p===0?1<<i:0),0)]++;
  const E=Array(32).fill(0n);
  for(let a=0;a<32;a++)for(let b=0;b<32;b++)E[a|b]+=D[a]*C[b];
  D=E;
 }
 return D[31];
}
const P=[13,19,23,29,31,37,41,43,47], R=[];
for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)
 for(let k=j+1;k<P.length;k++){
 const M=[17,P[i],P[j],P[k]], c=A.map(x=>count(x,M));
 R.push({M,c,N:c.reduce((a,b)=>a*b),D:M.reduce((a,b)=>a*BigInt(b),1n)**6n});
}
R.sort((a,b)=>a.N*b.D>b.N*a.D?-1:a.N*b.D<b.N*a.D?1:0);
if(R[0].M.join()!=='17,13,23,29'||R[0].N!==15680n||
   R[0].N*R[1].D<=R[1].N*R[0].D||R[1].M.join()!=='17,13,23,31')
 throw Error('density');
```

Optimizing independent occupancy of the six guard neighborhoods and optimizing their additive gluing really select different prime menus.
