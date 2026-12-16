# Exact ambiguity fibers are gain-colorings at each visible digit

Take [Hadamard's integral pivot ledger](https://github.com/eliottcassidy2000/absolute-shtuka/blob/83d736bedc1fe818438d7c31b491c1dc6329e842/sources/colliding-projective-chart-hidden-integral-frame.md) and [Euler's mixed-precision tree criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8a1cdc4d37ad53b0948a7303ca85f0cbfb107a51/sources/colliding-projective-unit-comparison-minimal-tree-precision.md). They recover an orbit if sufficiently many comparisons are supplied. Here we count **all** compatible orbits when the comparisons are incomplete, even when actual pairwise collision depths are also prescribed. The remaining readout is a gain-coloring, not just one arbitrary digit per disconnected component.

In the source chart keep the two anchors at 0 and (p^s), blow up their common disk and write (t=y/(1-y)). For each further point keep fixed its finite or reciprocal chart and its valuation (d_i); as in the source write its visible normalized unit as (w_i) modulo (p^{e_i}), inverting the unit in the reciprocal chart so that all units transform by the same factor. Ignore marks with no visible unit. Fix one actual configuration w, and consider alternate configurations w′ giving the same supplied ratios and the same pivot mark. Use (D_i=w'_i/w_i). After quotienting by the common principal-unit stabilizer there is a unique representative with (D_j=1) at the pivot j of largest precision: the low pivot mark makes this normalization legal. All chart restrictions and supplied observations are therefore constraints on D in one named frame.

## Equality edges and forbidden gains

If a comparison on an edge is known to precision a it gives (D_i=D_k\pmod {p^a}). For any pair in the same chart and with equal (d_i=d_k), a prescribed collision depth gives (v_p(w_i-w_k)=b) after subtracting the common depth (and the common blow-up). Indeed the Möbius denominators in that chart are units; inversion of a normalized unit does not change its difference valuation. Distinct chart types and unequal valuations have collision depth already determined by the type/depth data. A prescribed b gives equality (D_i=D_k\pmod{p^b}) and, if both marks have a next digit, a forbidden comparison at depth b+1. If b is the full visible depth there is no next-digit inequality.

At each level h collapse connected components of all equality edges with precision ≥h among visible vertices. Every component at h>1 lies in a unique parent component at level h−1. At depth one, color each component by a multiplicative unit (D_C\in\mathbb F_p^\times). For a finite-chart unit (w_i=t_i) at valuation zero exclude (D_C=-1/w_i) (since (1+t_i) must still be a unit). A pair whose exact collision valuation b is zero excludes the gain (D_i/D_k=w_k/w_i) mod p. Pin the pivot component to 1.

For each subsequent level h≥2 write the lift in a child component as (D_C=\lambda(1+p^{h-1} c_C)) modulo (p^h), where (lambda) is any common lift of the parent value and (c_C\in\mathbb F_p). A pair whose prescribed b=h−1 imposes the forbidden gain
```
            c_i−c_k ≠ (w_k−w_i)/(p^(h−1) w_i)  mod p.
```
Both its endpoints are in the same parent, and the formula follows by expanding (w_iD_i-w_kD_k); the parent unit cancels. Pin the pivot child to 0 using parent lift 1. Thus each level and parent has a finite gain-coloring count independent of the chosen lower digits. The **product** of those counts (times the depth-one count) is the exact number of compatible integral projective orbits. This permits forbidden loops or multiple gains without replacing them by simple-edge adjacency. With no collision inequalities, level h≥2 simply contributes (p^{c_h-1}), where (c_h) is the number of visible components; only the depth-one chart restrictions refine the corresponding ordinary component count.

## A cycle that really changes the fiber

At p=5 take r=2, s=1, with all six t-values finite units. Group marks into A=(a₁,a₂), B=(b₁,b₂), C=(c₁,c₂), with supplied ratios to precision 2 inside each group, and pin the low digit at a₁. Take
```
(a₁,a₂,b₁,b₂,c₁,c₂) = (1,18,6,2,12,3).
```
All six marks are distinct in the visible ring. Their only positive pairwise unit collision depths are one for a₁b₁, b₂c₁, c₂a₂. These force a common low multiplier; the second digits have three forbidden differences around the triangle A→B→C→A, all equal to 1. With A pinned there are (25-3\cdot5+3=13) assignments: cancelling all three inequalities simultaneously is impossible because the cycle gain is 3. Replace only a₂=18 by 23 in the reference frame. The pairwise collision data stay identical and all ratios are still supplied on the same graph with the same precisions, though the actual reference ratio values can change. Now the gains are (1,1,3), with sum zero, and the triple inclusion-exclusion term changes the fiber to **12**. Thus two profiles of the same precision and collision type with the same observation graph need not have the same ambiguity count.

This is a finite integral refinement of the [genus-zero Lean normalization crosswalk](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-02/src/P/M42001.lean#L12-L82), not a global height theorem or a definition of absolute shtukas. The marked graph enters in two different ways: equality edges contract; the first separating digit of a collision makes a gain edge that must *not* vanish.

```js
const p=5,mod=(x,m)=>(x%m+m)%m, edges=[[0,2],[3,4],[5,1]], E=[[0,1],[2,3],[4,5]];
for(const [w,expected] of [[[1,18,6,2,12,3],13],[[1,23,6,2,12,3],12]]){
 let count=0;for(let b=0;b<p;b++)for(let c=0;c<p;c++){
  const d=[1,1,1+5*b,1+5*b,1+5*c,1+5*c],X=w.map((x,j)=>mod(x*d[j],25));
  const val=z=>mod(z,5)?0:mod(z,25)?1:2;
  let good=true;
  for(let i=0;i<6;i++)for(let j=0;j<i;j++)if(val(w[i]-w[j])!==val(X[i]-X[j]))good=false;
  if(good)count++;
 }
 if(count!==expected)throw Error("fiber");
 const g=edges.map(([a,b])=>{let f=0;while(mod(f*w[a]-(w[b]-w[a])/5,p))f++;return f;});
 if((g.reduce((a,b)=>a+b,0)%5===0)!==(expected===12))throw Error("cycle gain");
}

```

## A gain-graph inclusion–exclusion polynomial

Each of the coloring factors above can be evaluated without enumerating full residue configurations. For a forced subcollection (F) of forbidden equalities (while doing inclusion–exclusion), the equations are soluble exactly when the gain around every cycle of (F) is zero additively, or one multiplicatively. Choose a root of a component and propagate its value along a spanning tree; each remaining edge is then precisely one cycle constraint. In a consistent component not containing a pin there are (|G|) values for the root, where (G=(\mathbb F_p,+)) at higher digits and (G=\mathbb F_p^\times) at the first. A pinned component contributes one choice, provided its pins agree after transport. Therefore a factor equals the signed sum over consistent (F) of ((-1)^{|F|}|G|^{c_{mathrm{free}}(F)}). For first-digit unary constraints, join the vertex to an auxiliary permanently pinned identity vertex by the corresponding forbidden gain edge; the same test applies (pins may be identified). Forbidden loops have their literal effect. This gives an exact comparison with an ordinary chromatic read: graph shape can be held fixed while changing which cycles are balanced, as in the 13-to-12 example.
