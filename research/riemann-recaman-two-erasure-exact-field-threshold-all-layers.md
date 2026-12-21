# Two-erasure full-rate matching layers: the field threshold is exact

For h≥4 and odd prime p put E=binom(h,2). The matching-layer design can retain the maximum binom(h−1,2)−2 independent field generators after **any two** matching deletions **if and only if p+1≥E**. The necessity and the tetrahedron were proved in [the two-erasure cycle criterion](./riemann-recaman-packed-layers-two-erasure-k4-exact.md). The five-layer sufficiency follows from [Euclid's uniform integer pair](https://github.com/eliottcassidy2000/math/blob/bb428b4260b99da385dece04d8f8064368aa5369/research/euclid-recaman-two-matching-erasure-k5-sharp-rates.md). Here is a uniform proof for all h≥6. This closes the *full-rate field threshold*, not the small-field lower-rate capacity for arbitrary h.

## 1. Pick slopes first, then balance nonzero weights

Orient K_h by index, and let B be the reduced incidence matrix (drop one vertex row). For a field-valued slope t_e on each edge, set M(t)=[B; B diag(t)]. If slopes are distinct, any vector w in ker M with all coordinates nonzero gives two circulations w and diag(t)w whose columns have distinct projective directions. Such a pair gives the full-rate design.

It is enough to arrange that deleting any single column of M still leaves full row rank 2(h−1). This means the deleted column is in the span of the others, hence that coordinate is not identically zero in ker M. A union of E coordinate hyperplanes cannot cover this kernel if p>E: each cuts the kernel by a fraction 1/p. In the range under consideration p>E holds automatically for h≥5: E is composite and E−1=(h−2)(h+1)/2 is composite, so the prime inequality p+1≥E implies p≥E+1.

## 2. Use spanning-tree pairs as nonvanishing certificates

For any two edge-disjoint spanning trees T,T', the maximal minor Δ_(T,T') of M using their union is a nonzero polynomial. Set t_e=0 on T and t_e=1 on T'. In that evaluation the two square incidence tree matrices on the diagonal are invertible. Each slope occurs with degree at most one in this determinant, and only when its edge lies in the union.

Choose a small list of tree pairs with empty intersection of their edge unions. Impose nonvanishing of all their minors and of the Vandermonde product over all E slopes. This is a nonzero polynomial. If each edge occurs in at most c of the chosen unions, the degree in each individual variable is at most E−1+c. If that is less than p, the polynomial cannot vanish everywhere on F_p^E, by successive univariate interpolation. A point where it is nonzero gives distinct slopes and, for every erased column, a nonzero minor avoiding it. Section 1 then constructs the repair plane.

- **h≥8:** Four pairwise edge-disjoint spanning trees suffice: pair them into two disjoint unions, so c=1. Paths on K₈ are 01234567, 13025746, 24061735, 36270514. At each new vertex attach one distinct new incident edge to each tree. Thus p>E suffices.
- **h=6,7:** Three pairwise edge-disjoint trees suffice: use the three pairs, so c=2. Paths on K₆ are 012345, 130524, 204153, and extend by one distinct edge per tree to K₇. Here E=15 or 21, and the first admissible primes 17 and 23 already satisfy p>E+1.

The construction reaches the strict projective bound without needing a Sidon pair-sum assignment; degree decoding still uses the original uncolored layer scores. This is stronger than merely showing the resulting cycle code works over sufficiently large primes.

## 3. Reproducible checks at the boundary

The deterministic sample search below also finds boundary witnesses for h=7,…,16 and their first eligible primes 23,29,37,47,59,67,79,97,107,127. It may use ∞ as an extra projective slope; the proof itself uses only finite slopes. The search is a check, not the completeness argument.

```js

function solve(h,p){
const E=[];for(let i=0;i<h;i++)for(let j=i+1;j<h;j++)E.push([i,j]);const n=E.length,m=2*(h-1);let seed=(h*65537+p)>>>0;
const rng=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n}
const mod=x=>(x%p+p)%p;
const inv=Array.from({length:p},(_,i)=>{for(let j=1;j<p;j++)if(i*j%p===1)return j;return 0});
for(let a=0;a<100;a++){
let zz=Array.from({length:p+1},(_,i)=>i);for(let k=p;k>0;k--){let l=rng(k+1);[zz[l],zz[k]]=[zz[k],zz[l]]}const slopes=zz.slice(0,n);
const directions=slopes.map(s=>s===p?[0,1]:[1,s]);
const B=Array.from({length:m},()=>Array(n).fill(0));
for(let e=0;e<n;e++){const [i,j]=E[e];for(let k=0;k<2;k++){if(i<h-1)B[2*i+k][e]=directions[e][k];if(j<h-1)B[2*j+k][e]=mod(-directions[e][k])}}
const piv=[],free=[]; let l=0;
for(let j=0;j<n;j++){const k=B.findIndex((b,k)=>k>=l&&b[j]);if(k<0){free.push(j);continue}[B[k],B[l]]=[B[l],B[k]];B[l]=B[l].map(x=>mod(x*inv[B[l][j]]));for(let i=0;i<m;i++)if(i!==l&&B[i][j]){const f=B[i][j];B[i]=B[i].map((x,c)=>mod(x-f*B[l][c]))}piv.push(j);l++}
for(let z=0;z<25;z++){const x=Array(n).fill(0);for(const j of free)x[j]=1+rng(p-1);for(let i=0;i<l;i++)x[piv[i]]=mod(-free.reduce((s,j)=>s+B[i][j]*x[j],0));if(x.some(y=>!y))continue;for(let j=0;j<h;j++)for(let k=0;k<2;k++)if(mod(E.reduce((a,[u,v],e)=>a+(u===j?1:v===j?-1:0)*x[e]*directions[e][k],0)))throw Error("not flow");return {h,p,slopes,weights:x,rank:l}}}
return {h,p,fail:true}
}

for(const [h,p] of [[7,23],[8,29],[9,37],[10,47],[11,59],[12,67],[13,79],[14,97],[15,107],[16,127]]) {
 const c=solve(h,p);
 if(c.fail || new Set(c.slopes).size!==h*(h-1)/2) throw Error("no certified pair");
 console.log(c);
}
```

## Bonus: the same proof at many erasures, with a quadratic field size

For t≥2 use t stacked row blocks B diag(s_e^j), j=0,…,t−1. For t edge-disjoint spanning trees, the minor on their union is nonzero: set all slopes in tree i to the same scalar α_i with the t scalars distinct. Multiplying the row blocks by the inverse Vandermonde matrix gives the t separate invertible tree incidences. Each involved slope has degree at most t−1 in the minor. If the graph has t+1 disjoint spanning trees, impose all t+1 minors obtained by omitting one tree; their unions have empty intersection and each edge occurs in at most t of them. Thus p>E−1+t(t−1) suffices. With 2t disjoint spanning trees, use two disjoint unions, and the bound improves to p>E+t−2. Complete graphs K_h have floor(h/2) disjoint spanning trees by the classical Hamilton path decomposition (or by deleting the common extra vertex from Walecki's odd-order Hamilton cycles). Once slopes and weights are selected, the t circulating rows w_e(1,s_e,…,s_e^(t−1)) have every t columns independent, giving full rate D−t after any t erasures. This generalizes the sufficient field-size side, without an exact threshold claim beyond two losses.
