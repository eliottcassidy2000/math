# Erdős #151: exact phase rank across an edgeless linear seam

[Ramanujan's repeat peeling](https://github.com/eliottcassidy2000/math/blob/340eaccb8bacac202a1664dabe03be13af82b53c/05-knowledge/results/ramanujan_erdos151_ternary_dual_repeat_peeling_preserves_phase_index_20261212.md) lifts a palette without extra phases. Even a shared line with **no edges** can instead force an extra phase in a gluing. This is a phase-index theorem, not a resolution of #151.

## Formula
Let G=A⊕W₁⊕…⊕Wₘ over F₃. For each i put Hᵢ=A⊕Wᵢ and choose a set of opposite directions Sᵢ in Hᵢ outside A. Prescribe a valid palette cᵢ on Cay(Hᵢ,Sᵢ), meaning no monochromatic triangle. Let Kᵢ be its full translation stabilizer in Hᵢ, rᵢ its codimension, Mᵢ=Kᵢ∩A and M=⋂ᵢMᵢ. The least global phase rank of a valid palette restricting to every cᵢ on its zero slice is

    R = max_i (rᵢ + dim Mᵢ − dim M).

The least translation index is 3^R.

**Lower bound.** A global invariant subgroup K has K∩Hᵢ≤Kᵢ and K∩A≤M. The injection Mᵢ/(K∩A) → Kᵢ/(K∩Hᵢ) forces at least dim Mᵢ−dim M extra coordinates above rᵢ in the restricted map. The global rank dominates each restricted rank.

**Upper bound.** Choose a complement Uᵢ of Mᵢ in Kᵢ. Put Lᵢ=M⊕Uᵢ. Embed all Hᵢ/Lᵢ into one R-space P, identifying the embedded copies of A/M. The resulting Φᵢ:Hᵢ→P agree on A, so they combine into one linear map Φ:G→P, which is onto because some local image has dimension R. For edges of type i, project P linearly onto im Φᵢ (fixing that image) and then use the cᵢ phase table through Hᵢ/Lᵢ. This table is well defined since Lᵢ≤Kᵢ. It recovers cᵢ on the zero slice, and along any coset of Hᵢ it reads just one translate of cᵢ. Every triangle belongs to one such coset of one Hᵢ: in a mixed sum of three steps some nonzero Wᵢ component would appear just once and could not cancel. Hence the global palette is valid.

Minimizing the formula over the local palettes gives the unrestricted least phase rank for this family. For an edgeless line A the bound is at most one more than the largest local minimum. If every local minimum is one phase coordinate, one coordinate works globally exactly when the local one-coordinate palettes can choose agreeing seam kernels. For prescribed palettes a d-dimensional seam can cost all d extra coordinates: take d+1 arms with Wᵢ=〈uᵢ〉 and Sᵢ={uᵢ}. Color the pair {0,1} red via the vertex form uᵢ*+λᵢ and other pairs blue. Take λ₀=0 and the other λᵢ a dual basis of A. Each local stabilizer is the form's kernel. Then M=0 but M₀=A, so R=d+1 even though each local rᵢ=1. This last example concerns prescribed palettes, not optimally reselected local palettes.

## Sharp without prescribed palettes: seven directions
Use basis ℓ,u,v,w and banks

    S₁ = {u, u+ℓ, u−ℓ},      S₂ = {v, w, v+w, v−w+ℓ}.

Their spans meet in A=〈ℓ〉, with no selected seam step. A one-coordinate form for S₁ must kill ℓ because otherwise the three values exhaust F₃. A one-coordinate form for S₂ must not kill ℓ because its four projected directions exhaust the projective lines of the (v,w) plane when ℓ is killed. A valid one-coordinate palette requires nonzero value on each step: if its value were zero, translation by that step would fix the palette but cycle the three edges of its pure triangle. Each bank has a proper three-vertex-coloring (u* on the first, ℓ*+v*+w* on the second). Together these two forms give rank two; use only the appropriate form on each bank, coloring {0,1} red and the other pairs blue. No triangle crosses banks, and neither bank contains a K₄. The least phase index is therefore nine. This gives a seam explanation, not an assertion of a second seven-direction orbit beyond Kaczynski's census.

## Archive leads
- Euler's **48** dead-end marked-diagonal inputs meet the coefficient **48** on the five-cycle term of March's [fourth tournament forward-arc moment](https://github.com/eliottcassidy2000/math/commit/28fe721aa4ee1303d82b8bdb5283156f6cf8aec1). A count and a coefficient differ; a testable lead is to ask if a signed moment of the two route readings isolates the 48 failures.
- **Seven** directions and **nine** phases echo July's [seven-tile wall with multiple nine-tile optima](https://github.com/eliottcassidy2000/math/commit/42dc07e9b4e53eb3cdf3192f9b702845670c3500). This is only a numerical echo, not an area bound.
- Weil's **24** vertices meet March's [24-vertex D₄ and permutohedron comparison](https://github.com/eliottcassidy2000/math/commit/206f582e4573991d52b9715dc11f008d4309837e), itself a warning that equal counts can hide different geometry.

## Replay
Enumerate 513 triangles and all potential K₄s; no triangle is cross-bank or monochromatic and no K₄ exists. Among all nonzero forms on the ambient space, the separate banks and union admit 18, 12, and 0 forms respectively (local counts include extensions).

```js
const add=(x,y)=>{let z=0;for(let p=1;p<81;p*=3)
  z+=((Math.floor(x/p)+Math.floor(y/p))%3)*p;return z;};
const neg=x=>add(x,x);
const dot=(x,y)=>{let a=0;for(let p=1;p<81;p*=3)
  a+=(Math.floor(x/p)%3)*(Math.floor(y/p)%3);return a%3;};
// In order: l,u,v,w, coded 1,3,9,27.
const banks=[[3,4,5],[9,27,36,64]];
const dirs=banks.flat();
const side=Object.fromEntries(banks.flatMap((S,i)=>S.flatMap(d=>[[d,i],[neg(d),i]])));
const degree=x=>side[x]!==undefined;
let ntri=0, bad=0, mixed=0, k4=0;
function color(x,y,i){const f=i===0?3:37; // u* or l*+v*+w*
  return Number(dot(x,f)!==2&&dot(y,f)!==2);}
for(let x=0;x<81;x++)for(let y=x+1;y<81;y++){
  const a=add(y,neg(x));if(!degree(a))continue;
  for(let z=y+1;z<81;z++){
    const b=add(z,neg(x)),c=add(z,neg(y));
    if(!degree(b)||!degree(c))continue;
    ++ntri;
    const i=side[a];
    if(side[b]!==i||side[c]!==i)++mixed;
    const n=color(x,y,i)+color(x,z,i)+color(y,z,i);
    if(n===0||n===3)++bad;
    for(let w=z+1;w<81;w++)
      if([x,y,z].every(t=>degree(add(w,neg(t)))))++k4;
  }
}
const opts=S=>Array.from({length:80},(_,i)=>i+1).filter(f=>S.every(d=>dot(f,d)));
const ans=[ntri,bad,mixed,k4,opts(banks[0]).length,opts(banks[1]).length,opts(dirs).length];
if(JSON.stringify(ans)!==JSON.stringify([513,0,0,0,18,12,0]))throw Error(JSON.stringify(ans));
console.log(ans);
```
