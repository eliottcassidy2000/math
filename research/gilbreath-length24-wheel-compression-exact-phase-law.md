# The grouped length-24 sieve has an exact wheel-cost law

The [eight-group mask sieve](https://github.com/eliottcassidy2000/math/blob/a54ecc8f3c47a83f72ea62b818c5a15ee5e12b8/research/shannon-gilbreath-length24-shared-selected-site-mask-sieve.md) saves a factor of about three in the wheel through 41. The savings are **not invariant** as the wheel grows: the exact compression is 2.72475 through 47, 2.16519 through 97, 1.72743 through 313, and 1.41099 through 4099. In fact the compression tends back to one at a rate proportional to 1/log Y. There is also a finite dynamic program for the best prime order before constructing the masks.

These statements count phase classes of the known 40 marked words, not surviving prime starts or simulated operation timings.

## Exact union accounting before generating a single phase

Use the [standalone 40-row catalogue and phase convention](https://github.com/eliottcassidy2000/math/blob/be3ad34b4f667692977cb66ee007a0e0e83aec4f/research/euler-gilbreath-cap-nine-length24-mask-sieve-through-ten-quadrillion.md). For a group G, the shifted selected sites of a word i are A_i. They are actual positions, not unshifted shapes; a group shares the progression variable in N+2310k. For a nonempty word subset I⊂G put A_I=⋃_(i∈I) A_i. Define c_p(I)=p−|A_I mod p| for p≥13: multiplication by 2310 is invertible at these primes, so c_p(I) is the count of allowed k classes for which *all* the words of I survive.

For any collection S of primes, the count of CRT phases with at least one surviving word is exactly

    U_G(S)=Σ_(nonempty I⊂G) (−1)^(|I|+1) ∏_(p∈S) c_p(I).

Without grouping the count is B_G(S)=Σ_(i∈G)∏_(p∈S)c_p({i}). These follow from inclusion-exclusion on survival sets and CRT on each intersection. No character of the histogram can replace the named overlaps. For construction work measured in candidate digits tried, appending p to S costs p U_G(S). Thus the precise optimum for a prescribed wheel is the subset DP

    best(∅)=0;   best(S)=min_(p∈S) [best(S−{p}) + p U_G(S−{p})].

Over the wheel through 41 the group types have these values (symmetrical groups give the same result):

| Words in group | Final CRT classes | Ascending-order tries | Optimal tries | One optimal order |
| ---: | ---: | ---: | ---: | --- |
| 9 | 1,200,724 | 2,781,016 | 2,779,520 | 17,13,19,23,29,31,41,37 |
| 3 | 798,966 | 1,945,609 | 1,888,675 | 17,13,19,23,29,31,41,37 |
| 4 | 250,104 | 622,545 | 622,514 | 17,13,23,19,29,31,37,41 |

This is exact for the cost model, not an instruction to replace a streaming sieve whose memory or vectorization changes the cost.

## The first correlation survives, but only logarithmically

Every shifted group lies in an interval of diameter at most 384. Above that prime cutoff, c_p(I)=p−|A_I| exactly. All individual masks have 28 sites and are distinct within their group. Group the inclusion-exclusion terms by t=|A_I| at the cutoff; write A_t for the signed aggregate over all eight groups, with the product of the small-prime counts through 384 already included. Then for Y≥384,

    U(Y)/B(Y) = 1 + Σ_(t≥29) (A_t/A_28) ∏_(384<p≤Y) (p−t)/(p−28).

This separates finite marked overlap from the universal per-site inflation at distant primes. The first coefficient is nonzero: −A_29/A_28=0.4137436588… . (It is an exact rational from the small-prime products.) One can also see its sign without cancellation: for a given 29-site union and fixed small-prime phase, if m of its 28-site words survive, its coefficient in −A_29 is m−1 when m≥1, and 0 otherwise, because any two different 28-subsets of that 29-set already have full union.

For fixed t each product is asymptotic to a positive constant times (log Y)^(28−t), by Mertens' prime product (the residual Euler factors differ from 1 by O(p⁻²)). So B(Y)/U(Y)=1+c/log Y+o(1/log Y) with c>0. This contrasts the sizable finite-wheel gain with the eventual loss of simultaneous survival. It complements the [atlas's shared-footprint capacity tests](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the exact first overlap remains visible even when most surviving phases carry only one word.

## Replay from the published rows

Use the rows literal in the linked standalone scan; this code just rebuilds the group masks and evaluates the two CRT formulas.

```js
const masks=rows.map(([w,s])=>{let N=2*s%1155;if(!(N%2))N+=1155;
  const a=[N];for(const d of w)a.push(a.at(-1)+2*Number(d));return a;});
const todo=new Set(masks.map((_,i)=>i)),G=[];
while(todo.size){let S=[[...todo][0]];todo.delete(S[0]);for(const i of S)
  for(const j of [...todo])if(masks[i].filter(x=>masks[j].includes(x)).length>=26){S.push(j);todo.delete(j);}G.push(S);}
const primes=X=>Array.from({length:X-12},(_,i)=>13+i).filter(p=>{
 for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});
const pop=n=>{let o=0;while(n){n&=n-1;o++;}return o;};
const sets=S=>Array.from({length:(1<<S.length)-1},(_,i)=>{
 let b=i+1;return [pop(b),[...new Set(S.flatMap((w,j)=>(b&(1<<j))?masks[w]:[]))]];});
const St=G.map(sets), wheel=primes(41);
for (const lists of St){
 const C=lists.map(([r,a])=>[r,wheel.map(p=>p-new Set(a.map(x=>x%p)).size)]);
 const count=sub=>C.reduce((n,[r,c])=>n+(r%2?1:-1)*c.reduce((t,x,i)=>t*((sub&(1<<i))?x:1),1),0);
 const best=[0], order=[[]];
 for(let s=1;s<1<<wheel.length;s++){
  best[s]=Infinity;for(let i=0;i<wheel.length;i++)if(s&(1<<i)){
   let u=s^(1<<i), x=best[u]+wheel[i]*count(u);
   if(x<best[s]){best[s]=x;order[s]=[...order[u],wheel[i]];}
  }
 }
 console.log(count(best.length-1),best.at(-1),order.at(-1));
}
for(const Y of [41,47,97,313,384,1291,4099]){
 let U=0n,B=0n;const p=primes(Y);
 for(const lists of St)for(const [r,A] of lists){
  let w=p.reduce((v,l)=>v*BigInt(l-(l>384?A.length:new Set(A.map(x=>x%l)).size)),1n);
  U+=r%2?w:-w;if(r===1)B+=w;
 }
 console.log(Y,Number(100000000n*B/U)/1e8);
}
```
