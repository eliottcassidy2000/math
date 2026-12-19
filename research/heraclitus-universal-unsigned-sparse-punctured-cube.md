# Sparsest universal unsigned banks at the punctured-cube distance

2026-12-19. [Riemann's rank-five construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8ffab0d1d0d15e5fbc049b4c80c8ec31a9a9c668/research/riemann-rank-five-six-erasure-sparsity-35.md) gives 35 entries in an optimal 15-row bank. The same sparsity bound is attained over the integers in **every** rank on the [one-puncture optimal-length line](https://github.com/eliottcassidy2000/math/blob/95a74c7bea2b2e59d5f4cb66d4d9f3c3d8b30a58/research/heraclitus-universal-punctured-affine-cube-six-erasures.md), using only 0 and 1.

**Uniform construction.** Put $r=d-1\ge2$. Index rows by the nonzero $x\in\{0,1\}^r$. Take the $r$ columns $1-x_i$ and a final column $\mathbf1_{x_1=x_2}$. Every column has exactly $2^{r-1}-1$ nonzero entries after puncturing. This minimizes total nonzeros: testing a single coordinate input forces every column to have at least that many.

To prove the all-prime guarantee, first keep the zero vertex. In a nonzero linear combination, if some coefficient of $1-x_i$ for $i\ge3$ is nonzero, pair vertices across that coordinate: at least half the values are nonzero. Otherwise restrict to the first two coordinates. The four rows on the three relevant columns are $(1,1,1)$ and the three standard coordinate vectors in some order. Every three of them are unimodular, so at most two of the four values can vanish over any field. Puncturing loses at most one nonzero report. The argument works over every field and hence for generation over the integers after the claimed number of erasures.

**Why the particular binary basis matters for unsigned lifts.** In the standard punctured affine cube (zero removed), the binary minimum-weight words are exactly $1+\beta\cdot x$ for $\beta\ne0$. A sparsest set of $d$ columns must choose an affine basis of $d$ such $\beta$'s. Its affine expression for zero uses an odd number $s\ge3$ of basis points, invariant under linear coordinate changes and relabeling. Conversely two such bases with the same $s$ are equivalent: relabel their $s$ marked points to agree and use the unique affine basis map; it fixes the expression for zero and thus is linear. The construction above uses $s=3$.

An unsigned lift is not guaranteed for a different orbit. In rank five choose the basis $e_1,e_2,e_3,e_4,e_1+e_2+e_3+e_4$, with $s=5$. Evaluate the binary words as literal 0/1 columns. Over $\mathbf F_3$, the sum of those five columns at $x$ of weight $w$ is $4-w+\mathbf1_{w\text{ even}}$. It vanishes on all ten vertices of weights one and two; thus this equally sparse optimal binary bank's *literal unsigned lift* fails after six erasures. This does not rule out another signed or integer lift of that binary bank. It distinguishes existence of an integer lift from keeping all the nonzero entries equal to 1.

Local row synthesis, not Frobenius descent. Replay checks the support distances in ranks three to five at four primes and the explicit rank-five failure.

```js
for(let d=3;d<=5;d++)for(const p of [2,3,5,7]){
 const rows=Array.from({length:2**(d-1)-1},(_,i)=>Array.from({length:d},(_,j)=>{
  const v=i+1;return j<d-1?1-(v>>j&1):Number((v&1)===(v>>1&1));}));
 let w=rows.length;
 for(let a=1;a<p**d;a++)w=Math.min(w,rows.reduce((s,r)=>s+Number(r.reduce((z,t,j)=>z+t*(Math.floor(a/p**j)%p),0)%p!==0),0));
 if(w!==2**(d-2)-1)throw Error([d,p,w]);
}
let zeros=[];for(let x=1;x<16;x++){
 const s=[0,1,2,3].reduce((a,j)=>a+(x>>j&1),0);
 if((4-s+Number(s%2===0))%3===0)zeros.push(x);
}
if(zeros.length!==10)throw Error(zeros);
```
