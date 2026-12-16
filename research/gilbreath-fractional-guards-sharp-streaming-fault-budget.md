# Off-lattice guards halve the exact streaming fault budget

For a finite nonnegative integer tape, suppose every fold supplies guard-minus-unguarded mass differences, with at most e erased reports and f arbitrarily wrong reports at each fold. With the initial guard positions known, the sharp number of fixed off-lattice guards for exact recovery of the left edge at every depth is **e+2f+1**. This combines the [integer-guard fault budget](https://github.com/eliottcassidy2000/math/blob/92221fe50925b30e31038bf4cc5642af6ac976ac/research/ramanujan_gilbreath_marked_guard_exact_fault_budget.md) with the [single fractional guard decoder](https://github.com/eliottcassidy2000/math/blob/a8eb19d233ab7b53a7991ded7e00064c6bd4a4c9/research/gilbreath-single-fractional-guard-mass-decoder.md). The earlier larger count concerns unscaled integer guards. There is no prime-wide height claim here.

## Decode a row, then propagate the clean state

Scale the original tape by an odd L≥3. A prepended guard of integer height g advances to g'=|g−Lb| when the original next wall cell to decode is b. The guarded-minus-unguarded mass difference is exactly the guard height, since the remaining row is the same in both triangles. Choose g not divisible by L. Its residue stays in the orbit {g,−g} mod L, so 2g is never 0 mod L.

Given the current **true** guard height g, the next reported height y individually identifies b whenever the report is honest. If g−y is divisible by L, return (g−y)/L; if g+y is divisible, return (g+y)/L. Exactly one applies for honest reports, since otherwise both would give 2g≡0. Reject any invalid report. Equivalently the map b↦|g−Lb| is injective on nonnegative integers: a collision between distinct heights would have midpoint g/L, forcing 2g≡0.

Use m=e+2f+1 such guards. At each row at least m−e−f=f+1 votes name the correct height, and at most f name any other. **Do not carry the noisy reported guard heights forward.** Once the wall cell is decoded, recompute every next guard height from its previous clean state and the decoded cell, including guards whose report was missing or wrong. This makes the induction work even under fresh faults at every fold. Scale three already works; to have distinct guard positions at every depth, take L=2m+1 and initial heights 1,…,m, whose residues up to sign are disjoint.

## Sharpness, even on realizable finite fold tapes

For any m≤e+2f, choose two tapes of D initial ones followed by 1 and 2 respectively, with D≥1. Their left-edge words agree through depth D−1 and have values 0 and 1 at depth D; after the first fold the only possible nonzero entry on either tape is at the right extreme and moves one site left per fold. All prior reports can be identical. At the final row their true report words differ in at most m positions. Erase at most e of the differing positions so at most 2f remain, then split the others into two groups of size at most f. A common received word can take the first tape's reports in one group and the second tape's in the other. It is within the fault budget of each, so exact recovery is impossible. This lower bound does not rely on the two candidate words being independently specifiable across folds.

## Finite replay

```js
const fold=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function edge(a){let w=[];while(a.length){w.push(a[0]);a=fold(a);}return w;}
const mod=(x,L)=>(x%L+L)%L;
function vote(g,y,L){
  if(y<0)return null;
  if(mod(g-y,L)===0)return g>=y?(g-y)/L:null;
  if(mod(g+y,L)===0)return (g+y)/L;
  return null;
}
let count=0;
for(let n=1;n<=6;n++){
 function go(a){
   if(a.length<n){for(let i=0;i<4;i++)go([...a,i]);return;}
   const w=edge(a), L=9;let g=[1,2,3,4]; // one erasure, one wrong answer
   for(let t=0;t<w.length;t++){
     const trueNext=g.map(z=>Math.abs(z-L*w[t]));
     const erased=t%4,bad=(t+1)%4,V=new Map();
     for(let i=0;i<4;i++)if(i!==erased){
       const y=i===bad?Math.abs(g[i]-L*(w[t]+1)):trueNext[i];
       const v=vote(g[i],y,L);
       if(v!==null)V.set(v,(V.get(v)||0)+1);
     }
     const [best]=[...V].sort((a,b)=>b[1]-a[1])[0];
     if(best!==w[t])throw Error(a);
     g=g.map(z=>Math.abs(z-L*best));
     if(g.some((z,i)=>z!==trueNext[i]))throw Error("dirty state");
   }
   count++;
 }
 go([]);
}
if(count!==5460)throw Error(count);
```
