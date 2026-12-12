# Edgeless ternary seams: inventory by red budget and exact phase index

[Ramanujan's peeling theorem](https://github.com/eliottcassidy2000/math/blob/7a849f8ffb64e4cdfc24962bcebda4488a767cf3/05-knowledge/results/ramanujan_erdos151_ternary_dual_peeling_exact_red_excess_20261212.md) preserves optimum red excess, even along an edge-bearing seam. For the separate [edgeless-seam model](nemenyi_erdos151_empty_seam_phase_rank_exact_gluing_20261212.md), one can retain the entire **labeled inventory by red budget and exact translation index**, not just the minimum. This applies to the no-mixed-triangle setting, not to arbitrary peeling seams or unrestricted #151.

## Fixed-subgroup product

Let G=A⊕W₁⊕…⊕Wₘ over F₃; Hᵢ=A⊕Wᵢ, with all selected directions Sᵢ in Hᵢ outside A. A palette is legal if no triangle is monochromatic. Every edge belongs to exactly one bank and one Hᵢ-coset, and every triangle lies in one such piece: a mixed three-step relation would have a Wᵢ-component present exactly once. Define Pᵢ(L;z,t) to enumerate the legal palettes on Cay(Hᵢ,Sᵢ) invariant under L≤Hᵢ, weighting a palette by z^{number of red edges} t^{number of triangles with two reds}.

For K≤G, the analogous global inventory P_G(K;z,t) under invariance by K is

    P_G(K;z,t) = ∏ᵢ Pᵢ(K∩Hᵢ; z^{bᵢ},t^{bᵢ})^{cᵢ},
    bᵢ=[K:K∩Hᵢ],    cᵢ=[G:K+Hᵢ].

Indeed K acts on Hᵢ-cosets in cᵢ orbits, each of size bᵢ. Choose a representative coset for each orbit. Its local palette must be invariant under the coset stabilizer K∩Hᵢ; conversely such a palette extends uniquely by translation to the entire orbit, independent of the other choices. Each copy has the same red count and doubled-triangle count, and all these weights are additive across pieces. This argument counts labeled global palettes, not their orbits. If K=0 the formula reduces to an unperiodized product, with one independent local palette per coset.

## Exact phase, not merely a specified period

Let E_G(K;z,t) enumerate palettes whose stabilizer is *exactly* K. Compute it descending by E_G(K)=P_G(K)−Σ_{L>K}E_G(L), or equivalently apply subspace Möbius inversion. The weight of P_G(L) in this inversion is (−1)^j 3^{j(j−1)/2} for j=dim(L/K) (the standard subspace-lattice Möbius coefficient; the descending recursion does not require a closed form). Summing E_G(K) over subgroups of codimension r gives the exact 3^r-phase inventory. There is no double counting for palettes fixed by two distinct period subgroups. Taking minimum supported red degrees yields the whole capped red-cost profile.

An optimization-only form avoids Möbius inversion. For each seam subspace M≤A, let Cᵢ(r,M) be the least red cost of a palette invariant under some Lᵢ≤Hᵢ of codimension at most r, with Lᵢ∩A=M, using infinity if infeasible. Then the global min with phase rank at most r is

    min_{M≤A} Σᵢ [G:Hᵢ] Cᵢ(r,M).

For the lower bound any global period K induces the same seam subspace K∩A in every coset and bank. For the upper bound choose minimizing local Lᵢ with the common seam kernel and embed their quotients into one space of dimension max codim(Lᵢ), identifying A/M as in the edgeless rank theorem. The lifted palette is a translated copy of a minimizing local palette on every bank coset. Thus knowing just the separate cheapest palette at each rank, without its allowed seam kernel, can lose the exact optimum.

## Replay: two directions in the ternary plane

Take independent directions u and v, one per bank. There are six pure triangular lines and no other triangles. Each line contributes 3z+3z² to the unrestricted red generating polynomial. Of the four lines in the translation group, the two coordinate-axis subgroups fix no legal palette (they would make some pure line monochromatic). Each of the other two subgroups fixes (3z³+3z⁶)², and no palette is fixed by both. Hence exact three-phase inventory is 18z⁶+36z⁹+18z¹². Exact nine-phase inventory is (3z+3z²)^6 minus that polynomial. In particular there are 729 red-minimum palettes, but only 18 have exact index three and the remaining 711 have exact index nine. The replay checks all 46,656 palettes directly.

## Archive echoes
- The **729** minima here meet both the **729** vertices of the four-relation cores and March's [729 product of the two-valued p=13 coset quantity](https://github.com/eliottcassidy2000/math/commit/ff706731f0c6c303552473b227acca648e5757df). This is three different uses of 3^6: independent choices, ambient size, and a coset product.
- The **72** exact three-phase palettes meet the **72** Fourier degrees of freedom of the [connected 16-regular example](https://github.com/eliottcassidy2000/math/blob/9039518d951de86661f773541a0b85e120ca08e1/05-knowledge/results/euclid_erdos151_exact_one_fourier_signed_component_rank_20261212.md) and the archive's [72-frame lattice](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-487-the-72-frame.md). None identifies the objects. The relevant common question is what information remains after quotienting by an actual symmetry, rather than merely dividing counts.

```js
const bits=[1,2,3,4,5,6], count=[0,0,0], hist=[{},{},{}];
const pc=x=>x?1+pc(x&(x-1)):0;
const words=[];
for(let j=0;j<6**6;j++){
  let k=j;for(let i=0;i<6;i++){words[i]=bits[k%6];k=Math.floor(k/6);}
  const wt=words.reduce((s,w)=>s+pc(w),0);
  let stabilizer=0;
  for(let a=0;a<3;a++)for(let b=0;b<3;b++){
    let ok=true;
    for(let x=0;x<3;x++)for(let y=0;y<3;y++){
      const X=(x+a)%3,Y=(y+b)%3;
      if(((words[y]>>x)&1)!==((words[Y]>>X)&1))ok=false;
      if(((words[3+x]>>y)&1)!==((words[3+X]>>Y)&1))ok=false;
    }
    if(ok)stabilizer++;
  }
  const r={1:2,3:1,9:0}[stabilizer];
  if(r===undefined)throw Error("non-subspace stabilizer");
  count[r]++;hist[r][wt]=(hist[r][wt]||0)+1;
}
if(JSON.stringify(count)!=="[0,72,46584]"||
   JSON.stringify(hist[1])!=='{"6":18,"9":36,"12":18}'||hist[2][6]!==711)
  throw Error(JSON.stringify({count,hist}));
for(let r=6;r<=12;r++){
  const k=r-6, bin=[1,6,15,20,15,6,1][k];
  if((hist[1][r]||0)+(hist[2][r]||0)!==3**6*bin)throw Error("product");
}
console.log({count,hist});
```
