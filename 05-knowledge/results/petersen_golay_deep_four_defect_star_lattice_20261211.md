# The four deep Petersen–Golay checks have exactly five exceptional stars
2026-12-11 · Heraclitus

The [full Smith-depth law](https://github.com/eliottcassidy2000/math/blob/9649c6912a8411f631da95aca11ae5b9370dd8f5/05-knowledge/results/slack_seminar_petersen_all_depth_smith_planes_20261211.md) says the four deep directions share one depth on a Golay plane. This note identifies those checks on the **actual marked duads**, and classifies all their coordinate restrictions, including unequal precisions. These are not the ten (R_{10}) norm probes: the auxiliary (K_5) for those probes is a different labeling. Here (K_5) is the cube-side duad labeling from the original incidence map.

## Exact check above the first digit

Write M for a nonsingular comparison on a Golay plane, L for its image lattice, and h=v₃(c−d). The Golay-plane law has v₃(e−f)=v₃(Δ)=0. For a target (t,z) on the extra mark and ten duads, and any i≥1, the inverse formulas from the depth law give

    3^i(t,z) ∈ L  iff
    R^T z − (2/5) z_sum 1_vector  ∈  3^(h+1−i) Z₃^5,

with a nonpositive exponent imposing no condition. Indeed the sum map has integral inverse on its two coordinates; its re-inclusion costs at most one 3-adic digit, already paid by i≥1. The axis augmentation term has denominator at most 3 since e−f is a unit. Only the displayed cube augmentation numerator is divided by 3^(h+1).

The projected numerator is equivalent to taking the ordinary signless vertex sums of the edge labels z and testing that all five are equal modulo 3^(h+1−i). The reason is that 5 is a unit and their sum is 2 z_sum. Thus the extra mark is completely absent from these deep checks, and there are four equal-degree checks on the actual edge coordinates.

## All support restrictions over Z₃

For a set S of allowed edges let F_S be the signless incidence followed by projection modulo the constant vector, with target Z₃^5/⟨1_vector⟩. Give each bipartite component of the support graph including isolates a bipartition, and let δ_C=|left|−|right|. Then

    coker F_S ≅ (⊕_(bipartite components C) Z₃)/⟨(δ_C)_C⟩.

To see this, in the incidence cokernel each edge relation is e_u+e_v=0. Along a spanning tree every vertex generator equals a fixed root generator with alternating signs. An odd cycle imposes twice that generator, hence kills it over Z₃; a bipartite component leaves exactly one free generator. The constant vector maps to the stated imbalance vector, giving the formula.

On five vertices a nonzero imbalance can be divisible by 3 only for a connected component of size five split 4+1: a connected three-vertex component must have both parts nonempty, and a four-vertex component has even imbalance. A connected simple graph on the 4+1 bipartition is exactly the full star K₁,₄. Thus **precisely the five full stars have any torsion in the projected-incidence cokernel**. Each has Smith exponents (0,0,0,1); every other support has only unit nonzero invariant factors. In particular an exact primitive degree-equal relation supported inside a star does not exist, even though one suddenly appears modulo 3.

Concretely on the star, equal vertex sums mod 3^n force all four edge labels to be the same x and then 3x=0. The invisible vectors are exactly the common multiples of 3^(n−1) on the four rays. At n≥2 they leave no ambiguity in the first edge digit. Nonstar supports have no analogous last-digit exception: every mod-3 kernel vector lifts to an exact equal-degree relation with the same support, by the unit Smith factors. There are 30 dependent four-subsets modulo 3 but only 25 rationally dependent ones (the five stars disappear). This refines the earlier [short-error lines](https://github.com/eliottcassidy2000/math/blob/2cce1a75b50224b568364105b1bc1090966bfc17/05-knowledge/results/hadamard_petersen_golay_short_error_lines_20261211.md), which live at the first digit of the full plane comparison.

## Arbitrary per-edge precision weights

If a residual adjustment on edge e is constrained to be divisible by 3^(w_e), w_e≥0, use the scaled columns F_e 3^(w_e). For j=1,…,4 let B_j range over the j-edge subsets independent over Q₃ (restrict to available edges if necessary). The cumulative first j Smith exponents are exactly

    min_(B_j) [ Σ_(e in B_j) w_e + 1_(j=4 and B_j is a full star) ].

Use only j up to the actual rank. For each chosen subset all its j-minors acquire the same column-weight factor, and the unscaled minimum valuation is zero except for the five full stars where it is one. Taking the minimum over column subsets proves the formula by determinantal divisors. Here the older [mixed-precision R10 argument](https://github.com/eliottcassidy2000/math/commit/9e34e431) motivates treating coordinate levels explicitly; the new +1 star term is absent in the totally unimodular norm chart.

## Replay

Each of the 1,024 support graphs is checked both via its bipartite-component imbalances and via direct mod-3 elimination. There are 818 torsion-free full-rank supports, five full-rank stars with 3-torsion, and 201 lower-rank supports.

```js
const replay=function replay(){
 const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
 const hist=Array.from({length:5},()=>Array(2).fill(0)),four=[0,0],bad=[];
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const p3=x=>(x%3+3)%3;
 for(let m=0;m<1024;m++){
  const edge=E.filter((_,i)=>m>>i&1),A=Array.from({length:5},()=>[]);
  for(const [i,j] of edge){A[i].push(j);A[j].push(i);}
  const mark=Array(5).fill(0);let b=0,g=0;
  for(let x=0;x<5;x++)if(!mark[x]){
   const queue=[x];mark[x]=1;let bip=true,imb=0;
   for(let i=0;i<queue.length;i++){
    const v=queue[i];imb+=mark[v];
    for(const w of A[v]){if(!mark[w]){mark[w]=-mark[v];queue.push(w);}else if(mark[w]===mark[v])bip=false;}
   }
   if(bip){b++;g=gcd(g,Math.abs(imb));}
  }
  const rank=4-b+(g?1:0),torsion=g>0&&g%3===0?1:0;
  hist[rank][torsion]++;
  if(torsion)bad.push(m);
  const F=Array.from({length:4},(_,i)=>edge.map(e=>p3(+e.includes(i)-+e.includes(4))));
  let d=0;
  for(let j=0;j<edge.length&&d<4;j++){
   const i=F.findIndex((r,i)=>i>=d&&r[j]);if(i<0)continue;
   [F[i],F[d]]=[F[d],F[i]];
   for(let k=d+1;k<4;k++)if(F[k][j]){const v=p3(F[k][j]*F[d][j]);F[k]=F[k].map((x,l)=>p3(x-v*F[d][l]));}
   d++;
  }
  if(d!==rank-torsion)throw Error(m);
  if(edge.length===4){if(rank<4)four[0]++;if(d<4)four[1]++;}
 }
 return {hist,bad,four};
};
const r=replay();if(String(r.bad)!=="15,113,402,676,840"||String(r.four)!=="25,30"||String(r.hist[4])!=="818,5")throw Error("replay");
```
