# A fixed-span wall witness can be cut out by the prime wheel

[The fixed-span flow radius](https://github.com/eliottcassidy2000/math/blob/3d468d2ae6a7b421ed7cc4bb8ce8cac314f0b468/research/gilbreath_marked_sheet_fixed_span_exact_interval_flow_20261214.md) and [Euler's magnitude-free inversion](https://github.com/eliottcassidy2000/abstract-structures/blob/22f9576c0fb7d3d7ffacd836ee49a261deb7aca4/cards/marked-ray-escape/gilbreath-fixed-span-flow-radius-magnitude-free.md) preserve the correct integer spans but do not guarantee prime realizability. The first arithmetic filter is not redundant: it increases the exact radius on one actual consecutive-prime fixture and makes another radius infinite.

## Actual four-prime examples

Use the three half-gaps as a period in the local fold model. On the sheet with all three comparisons negative, the signed margin at driver i is (d_i+d_(i+1)−d_(i+2))/2, with cyclic indices (equivalently, the unordered margins are sum(d)/2−d_i). Thus the sheet breaks iff the largest half-gap reaches or exceeds half the total. Fix the endpoint span and allow only positive integer half-gaps.

* The actual consecutive block **23,29,31,37** has half-gaps (3,1,3) and span 14. The fixed-span geometric radius is 1: the breaking words at that radius are (2,1,4) and (4,1,2). Both their full offset sets occupy every residue mod 3. Neither can occur with all labels above 3. The first wheel-admissible breaking radius is **2**, attained by (1,2,4), an actual consecutive block at **1997,1999,2003,2011**, also of span 14.
* The consecutive block **7,11,13,17** has half-gaps (2,1,2) and span 10. Without the wheel, the transformed word (1,1,3) breaks the sheet at radius 1. But positive three-part compositions of 5 other than (2,1,2) all occupy every residue mod 3. There is **no** wheel-admissible alternate comparison sheet anywhere at this fixed positive span. These are actual finite gap comparisons, not periodic stretches of the prime sequence or counterexamples at the Gilbreath wall.

## Exact wheel-filtered flow and conditional lifting

With r drivers and r+1 offset labels, only primes p≤r+1 can obstruct admissibility, by pigeonhole. Let W be their product. For positive half-gaps d_j+δ_j, let z_i=Σ_(j≤i)δ_j so the offset h_i is 2Σ_(j≤i)d_j+2z_i. Keep all exact span identifications on z. Enumerate a wheel residue ρ_v for each remaining potential component, with the anchored component at zero, and reject any assignment for which the h_i occupy every residue at some p≤r+1. In a retained assignment put z_v=W y_v+ρ_v. The gap box is again integral two-sided difference bounds on y: subtract the relevant ρ difference and divide by W with ceil/floor. Row objectives are affine in these potentials, so each feasible wheel class is solved by the same transshipment dual (detect infeasible difference bounds first). Maximizing across retained classes gives the exact physical **admissible** radius. This is finite and can be exponential in the quotient size; it is not an unconditional test of prime realizability.

Under the [linear-forms Dickson conjecture](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B49458BB98CB2D9C93ACF3BB09B4B08D/S0010437X16007296a.pdf), this admissible optimum is exactly the optimum over blocks that can occur infinitely often as genuine consecutive primes, up to translation. For an admissible offset set A, for each omitted offset t in its finite span choose a different prime q_t larger than the span and force the translate origin to be −t modulo q_t. The CRT yields a progression on which all omitted labels are composite for large origin. At each q_t the desired labels are nonzero; at all other primes the progression step is invertible and original admissibility applies. Dickson then supplies infinitely many translates with all desired labels prime. Conversely a covered residue class forces one of the labels to be a fixed small prime, so only finitely many translates exist. This is the same composite-intermediate device that appears in [Banks–Freiberg–Turnage-Butterbaugh's work on consecutive primes in tuples](https://arxiv.org/abs/1311.7003); the exact radius and the two examples do not use Dickson.

There is also a conditional **paired lift**. Given two finite admissible offset sets A and B, choose a shift K of B to align one missed residue of each set at every prime ≤|A|+|B|. The CRT chooses all these shifts simultaneously and allows K arbitrarily large, so the blocks can be disjoint. The union A∪(K+B) is admissible. Apply the same composite-intermediate construction to the whole union. Under Dickson, it occurs infinitely often as one consecutive-prime block containing the two prescribed patterns, with no extra primes between them. They need not share absolute endpoint labels, but each retains all of its specified internal spans. No claim is made about where such a block sits relative to the prime-2 wall.

## Archive moves

[The refuted Euler/Hamilton quotient](https://github.com/eliottcassidy2000/math/blob/b929bacd9a05f85a87390e8e0bcb197a8696b76b/04-computation/beta2_euler_hp_quotient.py) suggested testing the lift after compression instead of assuming every quotient vertex has the desired preimage. [The Goldbach/polygonal/Zeckendorf comparison](https://github.com/eliottcassidy2000/math/blob/fb7b1886d04a683b5015ecc77a1ba45655cc3a4e/07-reflections/goldbach-polygonal-zeckendorf-s501.md) suggested separating local residue density from the shape of a represented object. [The two-anchor hereditary CRT wheel](https://github.com/eliottcassidy2000/math/blob/db0896e29869feadbda2a53338854e2753738512/04-computation/lrc_two_anchor_hereditary_crt_wheel_codex_20260721.py) suggested gluing the two shifted offset sets by carrying their missed residue at each prime. These are proof seeds and not claims about those other open problems.

Exact replay enumerates all positive compositions at the two fixed spans and verifies actual consecutive-prime witnesses by sieving.

```js
const R=[[3,1,3],[2,1,2]], out=[];
for(const d of R){
  const S=d.reduce((a,b)=>a+b,0);let all=Infinity,wheel=Infinity;
  for(let a=1;a<S-1;a++) for(let b=1;b<S-a;b++){
   const y=[a,b,S-a-b];
   if(Math.max(...y)*2<S)continue;
   const k=Math.max(...y.map((x,i)=>Math.abs(x-d[i])));
   all=Math.min(all,k);
   if(new Set([0,2*a,2*(a+b),2*S].map(x=>x%3)).size<3)wheel=Math.min(wheel,k);
  }out.push([all,wheel]);
}
if(out[0].join()!=='1,2'||out[1].join()!=='1,Infinity')throw Error('radius');
const composite=new Uint8Array(2012),P=[];
for(let j=2;j<composite.length;j++)if(!composite[j]){
 P.push(j);for(let q=j*j;q<composite.length;q+=j)composite[q]=1;
}
for(const X of [[23,29,31,37],[1997,1999,2003,2011],[7,11,13,17]])
 if(P.slice(P.indexOf(X[0]),P.indexOf(X[0])+X.length).join()!==X.join())throw Error('prime fixture');
```
