# Erdős #40: a reflection budget for high-overlap shifts of a repeated tile

December 12, 2026. **Proved finite restriction**, not a solution of [Erdős #40](https://www.erdosproblems.com/40).

[Euler's transverse half-loss theorem](https://github.com/eliottcassidy2000/math/commit/0ae1fd33de24c20838df6ca6a7816e254c16bf68) uses intervals on an arithmetic grid. The reflection at a saturated sum replaces the grid and also bounds the *total* excess overlap across all shifts, including the exceptional shifts. [Euler's concurrent core argument](https://github.com/eliottcassidy2000/math/commit/0d76502939ea3149ba94fcc73b62f8ddac40bceb) also isolates a tile's maximum-sum core, but studies the differences of the **anchors** at the quarter-cap threshold, not shift overlap of the **tiled set** at the half cap.

## Statement

Write r_P(h) for the number of ordered representations of h by P+P. Let P be a nonempty finite integer tile, k=|P|, and fix h with m=r_P(h)=max r_P. Put Q=P∩(h−P). Then |Q|=m and reflection x↦h−x preserves Q. Suppose A is the disjoint union of a+P for a in an anchor set B, and the ordered sum cap of A is at most R=2m. Put N=|A| and L_e=|A∩(A−e)|. Then:

1. For every integer shift e with 2e outside (P−P)+(Q−Q), L_e≤(1−m/(2k))N.
2. Summed over *all* positive shifts,
       Σ_{e>0} (L_e − (1−m/(2k))N)_+ ≤ N m(R−1)/(4k).
   In particular at most m(R−1)/(4kη) positive shifts exceed (1−m/(2k)+η)N, regardless of the tile diameter or number of tiles.

For a symmetric P, m=k, so this is half-loss outside a tile-dependent bank and at most (2k−1)/(4η) positive shifts with overlap above (1/2+η)N. The exception test specializes to Euler's transverse congruence condition: for a progression of step d, the bank lies in dℤ. The converse need not hold: far enough shifts outside this bank may still be aligned modulo d, yet satisfy the half-loss bound.

## Local reflection and same-tile exceptions

At a fixed target tile b+P define the label indicators
```text
I_b(x) = 1 if a+x+e ∈ b+P for some a∈B
O_b(x) = 1 if c+x−e ∈ b+P for some c∈B
```
for x∈P. Each successful indicator identifies a unique a or c. Indeed if the same label x hits b+P from two starts, their difference is in P−P, contradicting disjointness of their two tiles. Thus summing indicators counts incoming and outgoing pairs, not merely labels that cover them.

For x∈Q, compare I_b(x) and O_b(h−x). If both are 1 and a≠c, their hit points in b+P sum to a+c+h. But the ordered cross-pairs between a+P and c+P already furnish 2m representations of that sum. The pair in b+P is additional even if b belongs to {a,c}, since both its endpoints belong to one tile. The cap rules this out.

Let E_e be the number of triples (a,b,x) with a,b∈B, x∈Q, and a+x+e and a+h−x−e both in b+P. Summing the two indicators charges at most one slot per reflected label pair, plus these same-tile exceptions. Each of the 2(k−m) indicators outside Q contributes at most 1. Each retained shift pair is counted twice globally, so
```text
2 L_e ≤ |B|(2k−m) + E_e.
```
For any charged triple the two target coordinates β,γ∈P satisfy 2e=β−γ+(h−x)−x. Hence the bank, without a condition on the coordinates of B. If e is outside it, equality in the bound requires exactly one successful indicator per reflected label pair and both indicators on every label outside Q.

## Exact mass of the exceptions

For a,b fixed, an ordered target pair β,γ∈P with β+γ=2(a−b)+h, together with x∈Q, uniquely determines e=b+β−a−x. Conversely these data reproduce that exception. Consequently
```text
Σ_{e∈ℤ} E_e = m Σ_{a,b∈B} r_P(2(a−b)+h) ≤ m R |B|.
```
For fixed a the inner sum counts pairs wholly inside the individual tiles b+P at a single sum 2a+h. These are distinct ordered representations in A; mixed-tile pairs could only decrease the available budget. By reflection E_−e=E_e. At zero exactly the triples with a=b work, by disjointness, so E_0=m|B|. The positive-shift excess is bounded by one half the remaining positive-shift exception budget. This gives the claimed constant.

The off-bank half-loss bound for a symmetric tile is sharp: take any symmetric tile P, and A=P∪(e+P) with e>2 diam P. The three pair-sum intervals are disjoint, the ordered cap is 2k, and L_e=k. Interleaving two length-k tiles of step 2 to form [0,2k−1] gives L_1=2k−1, so the exception cannot simply be deleted.

A partial tiling loses at most two shift pairs per omitted point. Thus if a disjoint tiled subset has N−u points in an N-point set of the same cap, use the same bound with the full-size threshold raised by (1+m/(2k))u. This conclusion still requires the tiling, or a sufficiently good partial tiling, to be given; no argument here forces one for an arbitrary putative counterexample to #40. In particular, the result does not control the pooled coverage of many shapes whose cross-convolutions do not attain the same peak.

## Exact replay

Node or browser JavaScript (wrap the body in a function). Output: 554 tilings, including 158 with asymmetric core m<k; 6,280 shifts, 310 with active exceptions and positive excess, 147 off-refund equalities, and 554 exception-mass identities.

```js
const subsets=n=>Array.from({length:(1<<n)-1},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>(i+1)>>j&1));
const reps=A=>{const r=new Map;for(const x of A)for(const y of A)r.set(x+y,1+(r.get(x+y)||0));return r};
let cases=0,shiftChecks=0,activeRefund=0,nonSym=0,sharp=0,identity=0;
for(const P of subsets(7).filter(P=>P[0]===0)){
 const r=reps(P),m=Math.max(...r.values()),h=[...r].find(v=>v[1]===m)[0],Q=P.filter(p=>P.includes(h-p)),V=new Set(P),diff=new Set(P.flatMap(x=>P.map(y=>x-y))),bank=new Set([...diff].flatMap(d=>Q.flatMap(x=>Q.map(y=>d+x-y))));
 for(const B of subsets(11).filter(B=>B[0]===0&&B.length>=2&&B.length<=4)){
  const A=B.flatMap(b=>P.map(p=>b+p)),S=new Set(A);if(S.size!==A.length)continue;
  const R=Math.max(...reps(A).values());if(R!==2*m)continue;
  cases++;if(m<P.length)nonSym++;
  const M=Math.max(...A),n=A.length;
  let Eall=m*B.length,LHS=0,rhs=0;
  for(const a of B)for(const b of B)rhs+=m*(r.get(2*(a-b)+h)||0);
  for(let e=1;e<=M;e++){
   let E=0;
   for(const a of B)for(const b of B)for(const p of Q)if(V.has(a+p+e-b)&&V.has(a+h-p-e-b))E++;
   const L=A.filter(x=>S.has(x+e)).length;
   if(2*L>2*n-B.length*m+E||E>0&&!bank.has(2*e))throw Error("local");
   Eall+=2*E;LHS+=Math.max(0,2*L-2*n+B.length*m);
   if(E>0&&2*L>2*n-B.length*m)activeRefund++;
   if(!E&&2*L===2*n-B.length*m)sharp++;
   shiftChecks++;
  }
  if(Eall!==rhs||Eall>m*R*B.length||2*LHS>m*(R-1)*B.length)throw Error("mass");
  identity++;
 }
}
return {cases,shiftChecks,activeRefund,nonSym,sharp,identity};
```

Archive prompts: [LRC prime involution](https://github.com/eliottcassidy2000/math/commit/e67766d6a3c1b96efdfa34f78a8134865b706734) separated the fixed part from reflected pairs; the [two tiling worlds](https://github.com/eliottcassidy2000/math/commit/7698ac668497e47914794938c6a240f5e1917a74) prompted replacing interval geometry with a disjoint tile operator; the [trees/converse correction](https://github.com/eliottcassidy2000/math/commit/0366b53630c12800d92b4ecbd7e70c3172f00d3d) prompted distinguishing reflection of a label from identity of the two tile owners. These are prompts, not imported implications.
