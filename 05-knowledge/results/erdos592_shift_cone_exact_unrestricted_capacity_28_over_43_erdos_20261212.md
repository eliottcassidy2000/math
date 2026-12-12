# Exact unrestricted shift-cone capacity: 28/43

**PROVED.** The maximum uniform edge retention of a random triangle-free subgraph of the countable shift cone is **28/43**. The finite n-label cone capacities decrease to this value. In particular **28/43 is a full-information upper bound on Darby's actual Γ₁ graph**, by [the arbitrarily large induced shift cones of Littlewood and Euclid](littlewood_erdos592_darby_actual_forward_links_induced_shift_graphs_20261212.md). The palette attaining 28/43 is local to a cone; we do not glue it across all Darby cones, compute the full Darby capacity, produce a finite palette, or settle Erdős #592.

The lower palette is [Fermat's mixture](fermat_erdos592_shift_cone_ordered_tag_palette_28_over_43_20261212.md). The new upper argument upgrades its sharp oriented-i.i.d. calculation to arbitrary kernels (with both directions and pair noise allowed), then removes the i.i.d. hypothesis altogether by Ramsey homogenization and spreadability. [Euclid's concurrent Ferrers approach](euclid_erdos592_ferrers_arbitrary_iid_pair_frontier_20261212.md) gives a different i.i.d. kernel reduction. The spreadability step below closes the unrestricted cone. It sharpens [Weil's unrestricted 29/44 bound](../../research/erdos592-darby-hilbert-neutral-pivot-edge-bound.md).

## 1. Eliminate both directions at a linear optimum

For a kernel W with 0≤W≤1 on a probability space of tags, put

    a(x) = ∫ W(y,x)dy,     b(x) = ∫ W(x,y)dy,
    m = ∫ W(x,y)dxdy,      c = ∫ a(x)b(x)dx.

Thus m is the single missing-spoke probability and c the two-missing-spoke probability on a chain of three independently tagged labels. Pair coins may be independent conditional on tags. We prove that for any fixed 0<λ<1, the infimum of c−λm over **arbitrary** kernels equals the infimum over oriented kernels. In particular the common oriented-tag constraints apply even with bidirected omissions.

For N equal-weight tags, minimize on the **full** N×N cube, allowing diagonal entries. For every entry, the derivative of c−λm in w_ij is N^−2(a_i+b_j−λ). This entry changes b_i and a_j; when i≠j the dependence is affine, and for i=j the derivative is evaluated at the current matrix. One-sided differentiation gives w_ij>0 ⇒ a_i+b_j≤λ and w_ij<1 ⇒ a_i+b_j≥λ, including on the diagonal. If a_i<a_j, comparison in each column gives w_ik≥w_jk: the opposite strict inequality would force a_i+b_k≥λ≥a_j+b_k. Thus strict comparison of incoming degrees orders whole rows, giving b_i≥b_j. Dually b_i<b_j gives a_i≥a_j. No column exception is needed.

Suppose a bidirected pair has a_i<a_j. Then b_i≥b_j and a_j+b_i≤λ. For each k with a_k<a_j, w_kj=1 from a_k+b_j<a_j+b_i≤λ. For each k with a_k≥a_j>a_i, b_k≤b_i and w_ik=1 from a_i+b_k<a_j+b_i≤λ. Hence a_j+b_i≥1, contradiction. If a_i=a_j=a but b_i>b_j, then a+b_i≤λ. For b_k<b_i we have w_ik=1. For b_k≥b_i>b_j, a_k≤a_j by dual monotonicity and w_kj=1. Again a_j+b_i≥1, contradiction. Finally if both degrees agree, say a_i=a_j=a and b_i=b_j=b, and a+b<λ, then a_k≤a gives w_kj=1 while a_k>a gives b_k≤b and w_ik=1. This would give a+b≥1. It follows that any bidirected pair at a minimizer has identical two degrees with a+b=λ.

For such a pair, lower one of its two off-diagonal entries to zero. Its derivative is zero, and since the off-diagonal dependence is affine with all other variables fixed, the new matrix is still an exact global minimizer. Repeat to remove every off-diagonal digon; each step removes one and creates none. **Now** clear the diagonal. The modified mass differs by at most 1/N, and the path probability by at most 2/N. Thus for every N, the minimum on the full cube can be matched within (2+λ)/N by an oriented kernel. No strict derivative claim about clearing diagonal entries is needed.

Approximate an arbitrary measurable kernel on [0,1]² by its averages on equal dyadic cells. These converge in L¹, and c and m are continuous in this norm (path error ≤ twice kernel error). The finite optimization and N→∞ prove the infimum statement. The same approximation covers finite weighted tags by realizing them as intervals of their weights. A fractional matrix with oriented support obeys the deterministic oriented inequalities by drawing each allowed tag arc independently: distinct arcs along a two-step path receive independent draws, and no path repeats a tag because loops and opposite arcs are absent.

At λ=11/18 the [oriented supporting line](fermat_erdos592_shift_cone_ordered_tag_palette_28_over_43_20261212.md) is

    c ≥ (11/18)m − 1/6.

Section 1 therefore proves exactly the same inequality for *every* W, not merely when W(x,y)+W(y,x)≤1. It passes to arbitrary mixtures. This is an optimization argument for a linear functional, not an assertion that an arbitrary kernel itself can be reoriented while preserving both moments.

## 2. No restriction to tag-generated selectors

On the isolated shift cone, write X_ij=1 when the spoke at (i,j), i<j, is omitted from a sampled triangle-free subgraph. The finite-dimensional laws of X need not be invariant under relabeling. A uniform retention ε implies the closed marginal inequalities

    Pr(X_ij=1) ≤ 1−ε,
    Pr(X_ij=1 or X_jk=1) ≥ ε    (i<j<k).

The second follows since a retained base edge requires at least one omitted spoke at the apex.

Pass to a jointly spreadable law as follows. For each k and each precision, color the increasing k-tuples by the coordinatewise discretized vector of probabilities of all binary patterns on their pairs. Each such coloring is finite. Infinite Ramsey gives a homogeneous infinite subsequence for each test; take nested infinite sets working for the first r tests, and relabel each set in its natural increasing order. A diagonal limit of the resulting cylinder laws is invariant under every increasing injection. The discrete color bins shrink to zero for each k. All the inequalities persist, since they involved finitely many coordinates. Starting with laws on arbitrarily large finite cones instead, first take a compactness limit on the infinite cone, then apply the same procedure.

Apply [Kallenberg's representation for jointly spreadable arrays](https://doi.org/10.1007/BF01058727), also stated for arrays indexed by increasing tuples in [his 1995 paper, p. 98](https://link.springer.com/content/pdf/10.1007/BF01199033.pdf#page=8). For increasing pairs it gives, in law,

    X_ij = F(U_empty,U_i,U_j,U_{ij}),

where the variables indexed by the empty set, singletons and unordered pairs are independent uniforms. Condition on U_empty, and average over the pair variable to obtain W(U_i,U_j). The ordered roles of U_i and U_j do **not** require W to be symmetric or oriented. The pair variables are independent for two distinct sides of a shift link, so the conditional one- and two-missing probabilities are exactly m and c from section 1.

Writing M=E m and C=E c, we now have

    M≤1−ε,      ε≤2M−C≤(25/18)M+1/6.

Eliminate M: 43ε≤28. This bounds the countable cone and the limit of the finite cone capacities, without constraining the selector's available information.

## 3. Equality and what transfers

In one sample choose k=3 with probability 27/43 or k=4 with probability 16/43. Give each underlying label an independent uniform tag in {1,…,k}. Omit the spoke at an increasing pair when its two tags strictly increase, and keep all base edges for which at least one spoke is omitted. This is always triangle-free. The spoke and base-edge retentions are (2/3,17/27) for k=3 and (5/8,11/16) for k=4, so both mixed marginals equal 28/43. This construction works for every finite cone and for the countable cone. The finite capacities are monotone under inclusions and cannot converge to anything larger by the compactness argument above.

Restriction to the actual finite cones proves the new upper bound on Γ₁. The local lower palette uses a sampled tag assignment of the cone's underlying labels; no common assignment or cross-cone edge consistency has been constructed, so equality for Γ₁ itself does not follow.

## Finite exact control (not the proof)

The integer-scaled minima of 18N³(c−11m/18) over all *binary* N×N matrices, with diagonal entries and opposite arcs allowed, are −22, −81, −192, −370 for N=2,3,4,5 respectively. The sweep has 33,620,496 matrices. This is a finite implementation check; the calculus and spreadability arguments are what cover all kernels and arbitrary palettes.

~~~js
const out=[];
for(let n=2;n<=5;n++){
  const pop=Array.from({length:2**n},(_,x)=>x.toString(2).replace(/0/g,"").length);
  let best=Infinity, ties=0;
  for(let mask=0;mask<2**(n*n);mask++){
    let i0=0,i1=0,i2=0,i3=0,i4=0,o0=0,o1=0,o2=0,o3=0,o4=0,t=mask;
    for(let j=0;j<n;j++){
      const r=t&((1<<n)-1);t>>>=n;
      switch(j){case 0:o0=pop[r];break;case 1:o1=pop[r];break;case 2:o2=pop[r];break;case 3:o3=pop[r];break;case 4:o4=pop[r];}
      i0+=r&1;i1+=(r>>1)&1;i2+=(r>>2)&1;i3+=(r>>3)&1;i4+=(r>>4)&1;
    }
    const e=i0+i1+i2+i3+i4,p=i0*o0+i1*o1+i2*o2+i3*o3+i4*o4;
    const score=18*p-11*n*e;
    if(score<best){best=score;ties=1;}else if(score===best)ties++;
  }
  out.push([n,best,ties]);
}
if(JSON.stringify(out)!=="[[2,-22,2],[3,-81,6],[4,-192,24],[5,-370,120]]")throw Error(JSON.stringify(out));
console.log(out);
~~~
