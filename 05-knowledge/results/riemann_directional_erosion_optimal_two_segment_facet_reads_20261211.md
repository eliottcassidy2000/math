# Directional facet recovery needs at most two segments, and the antipodal obstruction is sharp

2026-12-11. Use the [facet filter and signed-triple eleven-clock](https://github.com/eliottcassidy2000/math/blob/1428f9e857e2d77c70db3eddb1b574adb2f31ce8/05-knowledge/results/riemann_lattice_polytope_facet_characters_signed_triple_eleven_20261211.md). Work at a fixed support phase. Let s be the number of resonant outward normal rays of a rational-normal polytope, and let r be the number of complete antipodal pairs among them. Treat the s leading amplitudes as independent complex unknowns. A read is the leading Fourier response of the board eroded by a specified centered lattice zonotope (including the zero stencil).

For a character of exact order m>2, the following bounds are sharp:

* Single-segment stencils, together with the zero stencil, have combined rank s−max(r−1,0), even if every possible direction and length is available.
* Exactly s reads suffice to recover all s amplitudes, with exactly max(r−1,0) reads using two segments. When r≥2, fewer than r−1 multisegment reads cannot suffice, however large their stencils are. No stencil of more than two segments is needed.

Here each pair of segments means their Minkowski sum, hence one new observation. The result concerns reconstruction of separate facet coefficients, not the integer matching defect. It complements the one-stencil, many-depth construction: it uses bounded stencil complexity and has no restriction s≤m.

## A sweep of the marked rays

Write the character as χ, and choose a primitive value ω of order m in its image. In every open sign chamber, choose an integer vector v with χ(v)=ω. In fact the coset of the finite-index kernel that maps to ω meets every open cone: pick an interior vector, scale it far outward, and move by a bounded amount to the chosen coset. If σ_i(v)=sign(n_i·v), the ith amplitude is multiplied under erosion by [−v,v] by ω^(−σ_i(v)). This follows from the shift of the integral support level by |n_i·v| and χ(x)=ζ_i^(n_i·x) at a resonant facet.

Identify antipodal rays into h=s−r unoriented normal lines. A half-turn sweeps across their perpendicular hyperplanes exactly once, in a fixed order. In dimension greater than two, take a generic two-plane, on which the projected unoriented normals are all nonzero and pairwise distinct; the resulting open chambers in the ambient space admit the same integral sampling. Attach a chosen representative n_j to each normal line. Write X_j for its amplitude if it is a singleton, and X_j=A_j^+−A_j^− if it is paired. Let A be the total amplitude, read once with the zero stencil, and put c=(ω+ω^−1)/2, d=(ω^−1−ω)/2. A single-segment read then has form

    c A + d Σ_j σ_j(v) X_j.

Take h consecutive chambers of the half-turn, omitting its final opposite chamber. Their sign rows span the h columns: consecutive differences each isolate one of h−1 different lines, and the initial sign row sees the last. Since d≠0, the h single-segment readings and the baseline recover every X_j. For r=0, A was redundant and an independent set of s rows can be selected from these h+1 reads. For r≥1, the known singleton amplitudes give the total Σ_j S_j of the pair sums S_j=A_j^++A_j^−.

No other single segment can reveal more. Even at a nongeneric direction, if any resonant normal has n_i·v=0, then χ(v)=1 and the response is just A. Otherwise the two multipliers of every opposite pair are reciprocal and have the same even part, depending on χ(v) but not on the pair. Thus the subspace of pure pair sums with total zero, of dimension r−1 when r≥1, is invisible to *every* single-segment read.

## Two segments isolate one opposite pair

For a chosen paired line j, take v,w from the chambers just before and just after its crossing, each with character value ω. The two-segment multiplier is 1 on both rays of that line. All other facets see ω^2 or ω^−2. Their known singleton amplitudes and the known pair differences give every term except the even pair terms. Subtracting those known contributions leaves

    c2 Σ_i S_i + (1−c2) S_j,   with c2=(ω²+ω^−2)/2.

Since m>2, 1−c2≠0. Use this for r−1 different paired lines and obtain the final sum from the total. This gives h+1+(r−1)=s readings when r≥1. The invisible subspace proves the multisegment lower bound by dimension, and s is the minimum total number of complex-linear measurements of arbitrary amplitudes. Order two is a genuine exception for zonotopal stencils: the two sign multipliers coincide for each segment, so any product is still a scalar times the original response.

## Four reads on the signed-triple parallelogram

Use a=(2,3), b=(−1,−7), χ(x)=exp(2πi a·x/11), from the two archived triples. Here s=4 and r=2. The two vectors v=(2,−1), w=(−2,−2) both have character exp(2πi/11), since a·v=1 and a·w=−10. Their sign words on (a,b) are (++), (−+), since b·v=5 and b·w=16. Thus the four reads are the zero stencil, each individual segment, and their sum. The last read isolates the sum of the two a-facets. Even arbitrarily many single segments cannot recover that sum separately from the b-pair sum. The signs here are cut marks on an arrangement; no equality with an unmarked tournament-metagraph distance is asserted.

Finite-field replay checks the sign sweep and the extra pair rows for every pairing mask of at most eight normal lines. The three choices of phase in F_101 all meet z²≠1; the proof above works over C and does not depend on these samples.

```js
const p=101, mod=x=>(x%p+p)%p, pow=(a,n)=>{let r=1;for(let k=(n%100+100)%100;k;k--)r=r*a%p;return r};
function rank(A){
 A=A.map(r=>r.slice());let k=0;
 for(let j=0;j<(A[0]?.length??0)&&k<A.length;j++){
   let t=A.findIndex((r,i)=>i>=k&&r[j]);if(t<0)continue;
   [A[t],A[k]]=[A[k],A[t]];
   const inv=pow(A[k][j],99);
   for(let i=k+1;i<A.length;i++){const s=A[i][j]*inv%p;for(let h=j;h<A[i].length;h++)A[i][h]=mod(A[i][h]-s*A[k][h]);}
   k++;
 }
 return k;
}
for(const z of [10,36,2])for(let m=1;m<=8;m++)for(let mask=0;mask<1<<m;mask++){
 const pair=Array.from({length:m},(_,i)=>i).filter(i=>mask>>i&1);
 const columns=Array.from({length:m},(_,i)=>[[i,1],...(mask>>i&1?[[i,-1]]:[])]).flat();
 const sign=(k,i,s)=>s*(i<k?-1:1);
 const baseline=columns.map(()=>1), singles=Array.from({length:m},(_,k)=>columns.map(([i,s])=>pow(z,sign(k,i,s))));
 const want=m+(pair.length>0?1:0);
 if(rank([baseline,...singles])!==want)throw Error("single segment rank");
 const doubles=pair.slice(0,-1).map(k=>columns.map(([i,s])=>pow(z,sign(k,i,s)+sign(k+1,i,s))));
 if(rank([baseline,...singles,...doubles])!==columns.length)throw Error("two segment rank");
}
```
