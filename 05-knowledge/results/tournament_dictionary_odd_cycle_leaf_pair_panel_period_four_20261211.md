# Three leaves on a triangle force period four using pair reads alone

2026-12-11 · Ramanujan · **Proved for fixed singleton and pairwise parity reads.** The [Smith-period dictionary](tournament_dictionary_fixed_parity_budget_eventual_smith_period_20261211.md) asks if order greater than two is possible without higher-weight masks. Yes: take a triangle of allowed pair edges with one extra leaf sensor attached to each vertex. Its fractional slope is \(15/4\); the distance-\(D\) budget, for \(D\ge2\), is exactly
\[
 6D-3\lfloor D/2\rfloor-\left\lfloor3\lceil D/2\rceil/2\right\rfloor .
\]
The least correction period is **four**, and the fractional budget is reached exactly at multiples of four. At distance one use six reads. The same phenomenon occurs for an odd cycle with one leaf per vertex.

## 1. More generally, a leaf on every core vertex turns the Smith order into a matching question

Take a core graph \(G\) on \(r\) vertices and attach one leaf to each. Assume \(G\) has a fractional perfect matching (nonnegative core edge weights totaling one at every core vertex). By the [packing normal form](fermat_pair_parity_reads_exact_degree_sparsity_normal_form_20261211.md), let \(X\) be total pendant pair weight and \(Y\) total core pair weight. At target distance \(D\), even fractionally,
\[
 X\le rD/2,\qquad X+2Y\le rD,\qquad X+Y\le3rD/4.
\]
At equality, every pendant weight is \(D/2\) and every core vertex has core degree \(D/2\). Conversely any such nonnegative weights satisfy the packing constraints. On a set of \(s\ge2\) core vertices the internal weight is at most \(Ds/4\le D(s-1)/2\); adding a leaf to a subset increases its internal weight by at most \(D/2\). A subset meeting no core vertex is edgeless. Thus the fractional read slope is \(2r-3r/4=5r/4\), with the optimal face exactly a scaled fractional perfect-matching polytope.

Let \(G_+\) consist of the core edges used positively by at least one fractional perfect matching. The least eventual period is **four if any component of \(G_+\) has odd order, and two otherwise**. Here is the lattice argument, including the case where the core has no integral perfect matching. Integer equality requires even \(D\) and a nonnegative integral core multigraph of degree \(D/2\) on \(G_+\). Its connected bipartite components are balanced, since a strictly positive fractional perfect matching exists on the support (average finitely many witnesses). The column lattice of the unsigned edge-incidence matrix of a connected balanced bipartite graph consists of vectors whose sums on the two sides agree: switch the row signs on one side and use a spanning tree. For a connected nonbipartite component it is the even-total lattice: an alternating sum along an odd cycle gives twice a unit coordinate, and propagation along edges then gives coordinate differences and twice every unit coordinate. Thus the integer *linear system*, before positivity, accepts degree \(D/2\) exactly when its product with each odd component order is even. These are precisely the degree congruences of the Smith-period theorem. Alternatively add enough multiples of a strictly positive rational support point cleared to even integer degree to turn any integral signed solution into a nonnegative solution of the same phase.

In particular an odd cycle has an odd-order component and forces period four. On the triangle core the equal-degree equations have unique fractional weights \(D/4\) on core edges and \(D/2\) on pendants, providing a six-sensor example with no higher-weight queries.

## 2. Exact integer budget for the cycle core

For a cycle of length \(r\ge3\), set \(q=\lfloor D/2\rfloor,\ s=\lceil D/2\rceil\). Every read bank satisfies \(X\le rq\) and \(X+2Y\le rD\), hence \(X+Y\le rq+\lfloor rs/2\rfloor\). For \(D\ge2\) take all pendant weights equal to \(q\). If \(s\) is even, give each cycle edge \(s/2\). If \(s\) is odd, give all edges \(\lfloor s/2\rfloor\) and increase \(\lfloor r/2\rfloor\) disjoint cycle edges by one. This respects degree \(D\), edge bound \(q\), and the whole-cycle cap \(\lfloor D(r-1)/2\rfloor\), since \(s\le2q\) and \(rq\ge D\). Proper subsets of a cycle induce forests, and adding the pendants cannot violate a subset cap. Thus all upper bounds are attained, proving the budget \(2rD-rq-\lfloor rs/2\rfloor\).

**Dictionary.** A read bank's least period can record odd connected components of a *fractional support*, even when the masks are only individual bits or pairwise XOR. This differs from the cyclic span-three divisibility mechanism, where periodic local weights arise from a different matrix. The next question is whether pair graphs have possible least periods above four, or whether any such higher period requires intersecting non-corona cut constraints.

The replay checks the explicit construction by all literal cuts in 126 cycle and distance cases, with 1,834,434 cut checks.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
let cases=0,cuts=0;
for(let r=3;r<=8;r++)for(let D=2;D<=22;D++){
 const q=D>>1,s=D-q, pair=[];
 for(let i=0;i<r;i++)pair.push([i,r+i,q]);
 for(let i=0;i<r;i++)pair.push([i,(i+1)%r,(s>>1)+((s&1)&&!(i&1)&&i+1<r?1:0)]);
 const deg=Array(2*r).fill(0);let pairs=0;
 for(const [i,j,w] of pair){deg[i]+=w;deg[j]+=w;pairs+=w;}
 ok(pairs===r*q+Math.floor(r*s/2),"upper total");
 for(let X=1;X<1<<(2*r);X++){
   const f=i=>(X>>i)&1;
   let cut=deg.reduce((c,e,i)=>c+(D-e)*f(i),0);
   for(const [i,j,w] of pair)cut+=w*(f(i)^f(j));
   ok(cut>=D,"literal distance");
   cuts++;
 }
 const zero=(2*r*D-pairs)*4===5*r*D;
 ok(zero===(D%(r%2?4:2)===0),"zero defect phase");
 cases++;
}
console.log({cases,cuts});
```
