# Three to five equal short gaps: prime plateaus defeat balanced run allocation

Extend [Fermat's two-short primorial result](https://github.com/eliottcassidy2000/math/blob/354b20293876ab61a24ec242afa06ee7b12cf04a/research/fermat-gilbreath-two-short-gaps-half-primorial-at-dyadic-depth.md). At dyadic depth t, put k equal short even gaps A among t+1 gaps, the others equal to even B>A. The apex is B−A exactly when one and only one endpoint is short. Orient that endpoint first. Write the pattern A B^{r₁} … A B^{r_k}, with r_k>0 and other r_i≥0. Then H=ceil((t+1−k)/k) is the pigeonhole lower bound on the longest run, so the primorial through H+1 divides B. But a shortest longest run need not yield the best marks on the shared residue board.

At t=32, k=3, the balanced run vector (10,10,10) fails at B=2310 for every 0<A<B. The asymmetric vector (8,11,11) with A=18 works at precisely this B; the move from 10 to 11 crosses no new prime in the required divisor bound. Moreover t=32, k=4 has exact B=630 (not 210 or 420), whereas k=5 has B=420. Merely lowering the primorial cutoff cannot account for those differences. The table below is for all-prime wheel feasibility, not actual consecutive-prime occurrence.

| t | k | Exact least B | One A | Run vector |
|---|---|---|---|---|
| 8 | 3 | 12 | 6 | 1,2,3 |
| 16 | 3 | 30 | 18 | 5,5,4 |
| 32 | 3 | 2310 | 18 | 8,11,11 |
| 16 | 4 | 30 | 6 | 0,4,4,5 |
| 32 | 4 | 630 | 42 | 6,7,8,8 |
| 32 | 5 | 420 | 210 | 4,5,5,9,5 |

## Exact filter and a general nesting fixture

The Pascal/XOR argument is unchanged for any k, since t is a power of two. Let p₀ be the least prime not dividing B. A run of r long gaps visits r+1 successive nonzero-step residues modulo p₀, so r≤p₀−2. For p|B the board is exactly {0,A,…,kA}; it fills p iff p≤k and p∤A. For p∤B and p≤t+2 it suffices to mark partial sums directly; larger primes cannot fill. These are necessary and sufficient wheel tests. Orienting by reflection preserves feasibility. Intermediate r_i=0 must be allowed, as the t=16 four-short witness shows.

There is an exact Ferrers nesting at every fixed k: when H>D=kH−(t+1−k), take all r_i=H except the last r_k=H−D. At a prime p∤B, p>H+1, the single ratio A/B=−H nests every run, *and the origin*, in [−H,0] modulo p. At p|B only the small-prime condition on A remains. This is a local same-address construction, not a proof that one A in (0,B) can serve every prime at the primorial floor. Indeed at t=32,k=3 it suggests a balanced carrier that fails globally while the asymmetric carrier passes. This fits [atlas C13](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the marked shared offset matters beyond the pure checks.

In an independent ordinary prime sieve through 30 million, no depth-eight consecutive-prime block with exactly two equal short gaps, seven equal long gaps B≤300 and one short endpoint was found, across all placements and both orientations. This finite zero concerns actual primes and does not exclude any admissible pattern in perpetuity.

## Exact wheel replay

```js
const primes=n=>Array.from({length:n-1},(_,i)=>i+2).filter(p=>{
 for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;
});
function good(A,B,R,tail){
 return tail.every(p=>{
  let seen=new Uint8Array(p),u=0;seen[0]=1;
  for(let r of R){u=(u+A)%p;seen[u]=1;
   while(r--){u=(u+B)%p;seen[u]=1;}}
  return seen.includes(0);
 });
}
function least(t,k,Bmax){
 const ps=primes(t+2),H=Math.ceil((t+1-k)/k);
 const P=ps.filter(p=>p<=H+1).reduce((x,p)=>x*p,1);
 for(let B=P;B<=Bmax;B+=P){
  const tail=ps.filter(p=>B%p),cap=(tail[0]??(t+3))-2,R=[];
  function gen(n,j,r){
   if(!j){if(!n&&r.at(-1)>0)R.push(r);return;}
   for(let x=Math.max(0,n-(j-1)*cap);x<=Math.min(cap,n);x++)gen(n-x,j-1,[...r,x]);
  }
  gen(t+1-k,k,[]);
  const d=ps.filter(p=>p<=k&&B%p===0).reduce((x,p)=>x*p,1);
  for(let A=d;A<B;A+=d)for(let r of R)if(good(A,B,r,tail))return [B,A,r];
 }
}
for(let [t,k,b] of [[8,3,12],[16,3,30],[32,3,2310],[16,4,30],[32,4,630],[32,5,420]]){
 const row=least(t,k,b);if(row?.[0]!==b)throw Error("wrong minimum");
 console.log(t,k,row);
}
for(let A=6;A<2310;A+=6)
 if(good(A,2310,[10,10,10],primes(34).filter(p=>2310%p)))throw Error("balanced surprise");
```
