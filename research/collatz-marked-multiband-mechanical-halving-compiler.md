# Compile a named Collatz band word into at most L+1 halving words

**Finite exact shape theorem.** Builds on [the sharp one-band suffix width](https://github.com/eliottcassidy2000/math/blob/2af28af968da0f3c4820095adcdc3b358bfebe30/research/collatz-dyadic-rotation-suffix-gap-width.md), and on [Neményi's multiband crossing budget](https://github.com/eliottcassidy2000/math/blob/583073709b6c447bf9d229cec46e2ae3d90dea4f/research/collatz-ordered-gap-ratio-multiband-crossing-quota.md). It counts *local paired trajectories with prescribed bands*, not hypothetical complete cycles.
     
Let β=log₂3. Mark dyadic bands b_0,…,b_L, where band b is [2^b m,2^(b+1)m), b≥0. Use the accelerated odd Collatz map and H_q to denote the total number of halvings in the **last** q moves of an in-band or multiband trajectory. For sufficiently large m (depending on L only), every trajectory with these bands has some ideal terminal fractional phase θ∈[0,1) with
     
    H_q = b_(L−q)−b_L + ceil(qβ−θ)     (q=0,…,L).
     
Conversely every vector occurring on an open phase interval of this formula with H_q−H_(q−1)≥1 is realized by **two actual odd trajectories** in the prescribed bands, with the minimum possible local gaps for that halving word. Both initial odds can be chosen prime to 3. Consequently a named multiband read lets us list up to L+1 options, rather than enumerate a separate halving budget at each step or all binary words. One can keep the minimum width separately by band, or a Pareto set of width vectors if bands have different budgets.

## Proof
     
Looking backwards along a genuine trajectory, write E_q for the sum of log₂(1+1/(3x)) over its last q odd sources. If θ₀ is the actual terminal phase, the earlier phase relative to its named band is
     
    b_L−b_(L−q) + θ₀ − qβ − E_q + H_q ∈ [0,1).
     
Thus H_q=b_(L−q)−b_L+ceil(qβ+E_q−θ₀). As all x≥m, 0≤E_q≤L/(3m log 2). The fractions {qβ} for 1≤q≤L are distinct interior points of (0,1). Choose m so that the error is smaller than their minimum separation from each other and the endpoints. Then each threshold simply moves to the right by E_q without changing order. The set of threshold flags as θ₀ varies is exactly the same as for the ideal thresholds, choosing the interior of the appropriate interval even if θ₀ is a threshold. This proves necessity. A completely elementary sufficient cutoff is m> 4L·3^L: for each q≤L the distance of qβ to an integer is at least 1/(2·3^q log 2), by the integer separation between 3^q and a power of 2 and the mean value theorem for log. The separation between two fractional thresholds follows by taking their index difference.
     
For the reverse implication, fix an interior ideal terminal phase yielding an admissible vector. Each of the implied reference positions is strictly inside its named band. The specified positive halving word fixes one initial odd residue modulo 2^(H_L+1), by the cylinder argument: after its first step, moving within that first-step cylinder changes the next odd value by 6, a unit times 2 in further odd coordinates. Choose x_0 in that residue near the reference scale, and y_0=x_0+2^(H_L+1). Pick x_0 in the one residue class mod 3 for which neither is divisible by 3, possible by CRT at bounded additional displacement. For sufficiently large m, finite affine drift and the additive cylinder adjustment cannot push either trajectory beyond its marked bounds. Along the real pair the minimum gap vector is attained, with jth gap
     
    2·3^j·2^H_(L−j).
     
Indeed the terminal gap must be divisible by 2·3^L and this choice attains equality. In particular the occurrence of these atoms does not depend on replacing actual integers by continuous variables. No adjacency to other orbit sites, common complete cycle, or simultaneous optimality across different chains is asserted.

## Small exact tests
     
- Band word (0,1,0): the only chronological halving words are (1,2) and (1,3). The associated gap vectors are (16,24,18) and (32,48,18); total minimum 58. The order-3 one-band minimum 46 cannot be reused for this marked excursion.
- Band word (0,1,2,0): the only chronological word is (1,1,3), giving (64,96,144,54) and total width 358. The marked intermediate rung is what forbids any two-halving return.
     
The following replay uses floating point only to display the short example intervals. For exact larger inputs, order fractional parts by comparing 3^u/2^floor(uβ) via cross-multiplication, with floor obtained from binary length; update each threshold flag symbolically. Thus the compiler itself is entirely integral.
     
```js
const assert=require("node:assert/strict");
function compile(b){
 const L=b.length-1;
 const J=Array.from({length:L},(_,i)=>i+1);
 const floor=q=>BigInt((3n**BigInt(q)).toString(2).length-1);
 J.sort((u,v)=>{
   const a=3n**BigInt(u)*2n**floor(v), d=3n**BigInt(v)*2n**floor(u);
   return a<d?-1:a>d?1:0;
 });
 const h=[0n,...J.map(()=>0n)];
 for(const q of J)h[q]=BigInt(b[L-q]-b[L])+floor(q)+1n;
 const out=[];
 function take(){
   const dv=h.slice(1).map((x,i)=>x-h[i]);
   if(dv.some(x=>x<1n))return;
   const widths=h.map((_,i)=>2n*3n**BigInt(i)*2n**h[L-i]);
   out.push([dv.reverse().map(Number), Number(widths.reduce((a,b)=>a+b,0n))]);
 }
 take();for(const q of J){h[q]--;take();}return out;
}
assert.deepEqual(compile([0,1,0]).sort(),[[[1,2],58],[[1,3],98]]);
assert.deepEqual(compile([0,1,2,0]),[[[1,1,3],358]]);
```
