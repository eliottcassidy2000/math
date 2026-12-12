# Singleton layers can always be compressed to three weighted representatives
2026-12-12 · riemann

In a full ternary seam K_(m,m,m), freeze the m layer diagonals,
each a legal three-vertex word (one or two red edges). Minimize
total red edges under no monochromatic triangle.

**Exact compression.** For every population vector, some optimum
has all copies of each of the three one-red types interchangeable:
they are simultaneous clones of one weighted representative layer.
The two-red layers may remain individual. Consequently if B is
the number of two-red layers, the exact schedule problem has
O((B+1)^9) states and O((B+1)^2) transitions per state,
regardless of how large the singleton populations are. This
improves the exponent in the
[six-type schedule recurrence](https://github.com/eliottcassidy2000/math/blob/273b533bbb42f0f1bfede846059b086b0b7cb340/05-knowledge/results/erdos151_full_seam_six_types_20261212/README.md)
without imposing a shape on the double populations.

In particular, when each two-red word occurs at most once,
the one-of-each-type weighted sampling lower bound is exact.
This is a genuine face of the parameter cone, not a claim
that sampling works when two-red words have many copies:
[the skew seam](https://github.com/eliottcassidy2000/math/blob/d9cb46a74e5178c80afdc65316ac2769fcfead5d/05-knowledge/results/kaczynski_erdos151_skew_full_seam_sampling_gap_exact_20261212.md)
explicitly shows otherwise.

## Symmetrize singletons without paying for clashes

Consider a type with one red diagonal edge, and q copies in any
optimal coloring. Two of its copies have at least two red
off-diagonal edges between them: take the same blue diagonal
pair in each copy, and complete it with the third vertex from the
other copy. Both triangles must see red, and their sets of
candidate off-diagonal edges are disjoint. Thus the q copies
pay at least 2·binom(q,2) within the type, plus their q frozen reds.

Choose a layer of this type minimizing its total red incidence
to other types. Replace every other copy by an exact clone
of that chosen layer in all three parts. This creates no
monochromatic triangle: every new triangle maps to an old
triangle on three distinct parts under the projection to the
representative. It does not increase cross-type cost, because
the least incidence is no more than the average. Within the
type, its unique red diagonal pair is now red on every cross
contact between the two associated parts, exactly two red
off-diagonal edges per pair of copies. Thus within-type cost
also cannot increase.

Repeat for the other singleton types. A previously cloned type
remains interchangeable when a later type is replaced: each
new interaction is read from the same representative, and was
already identical across its earlier clones. The statement is
simultaneous, not a separate existence result on three faces.

## Exact weighted schedule

Take one representative per nonempty singleton class and retain
the individual doubled layers. Apply the normal form of the
six-type schedule to this weighted graph: edges between representatives
have their multiplicity of physical contacts. Making a nonfrozen
edge blue within a two-part strong block does not increase red
cost at any positive multiplicity. Clone the resulting singleton
representatives back into their original masses.

For a one-red diagonal chain the lone red pair joins the first
and third vertices in the order; it cannot be a tied pair,
because its middle vertex is in the third part. Consequently
the three vertices of a singleton type simply advance as three
weighted batches, one part at a time. At cursor c∈{0,1,2},
a batch of size q in part U adds q P_pred(U) red edges, with
P recording the physical sizes of earlier parts. A doubled
bundle U,V of size q still adds q(P_pred(U)+P_U+1), as usual.
There are at most 4³ singleton cursor states. For a doubled
population n_j there are binom(n_j+3,3) cursor count states.
This proves the bound in B and can be used with arbitrarily
large integer weights on singletons; the cost arithmetic is
in the bit size of the masses.

When each doubled population is ≤1, sample one layer from each
nonempty type. Every pair of types contributes its physical
product weight to the cross cost, while the same-type baselines
are 2·binom(q,2). This lower bound is tight: blow up a weighted
optimal sample only at singleton types and the argument above
realizes those baselines exactly. There is no asymptotic or
balanced-population assumption. The 4⁶-state implementation below
covers that face; the general algorithm additionally counts
individual doubled-layer cursor occupancies.

```js
const W=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],dbl=[1,0,0,1,1,0];
const cyc=a=>(a+1)%3,pr=a=>(a+2)%3;
const st=Array.from({length:4096},(_,m)=>W.map((_,i)=>m>>(2*i)&3));
function bunched(n,cross=false){
 const D=new Int32Array(4096).fill(1e8);let init=n.reduce((s,a,i)=>s+(a?0:3<<(2*i)),0);
 D[init]=0;
 const move=(q,c,m)=>{if(D[q]>D[m]+c)D[q]=D[m]+c;};
 for(let m=init;m<4095;m++)if(D[m]<1e8){
  const t=st[m],P=[0,0,0];
  for(let i=0;i<6;i++)for(let j=0;j<t[i];j++)P[W[i][j]]+=n[i];
  for(let i=0;i<6;i++)if(t[i]<3){
   const u=W[i][t[i]],g=pr(u),extra=cross&&W[i].slice(0,t[i]).includes(g)?n[i]:0;
   move(m+(1<<(2*i)),n[i]*(P[g]-extra),m);
  }
  for(let u=0;u<3;u++){
   let F=[];for(let i=0;i<6;i++)if(t[i]<2&&W[i][t[i]]===u&&W[i][t[i]+1]===cyc(u))F.push(i);
   for(let mask=1;mask<(1<<F.length);mask++){
    const B=F.filter((_,i)=>mask>>i&1),q=B.reduce((a,i)=>a+n[i],0),e=B.reduce((a,i)=>a+(t[i]===1?n[i]**2:0),0);
    const next=m+B.reduce((a,i)=>a+(2<<(2*i)),0);
    move(next,q*(P[pr(u)]+P[u]+(cross?0:1))-(cross?e:0),m);
   }
  }
 }
 return D[4095]+(cross?n.reduce((a,x,i)=>a+x*(x-1+1+dbl[i]),0):0);
}
for(let k=1;k<=12;k++){
 // singleton counts k; one of each double type
 const n=[1,k,k,1,1,k],f=bunched(n);
 if(f!==bunched(n,true)||f!==10*k*k+19*k+12)throw Error(k);
}
```

## Marked comparisons
- [Separately balanced six-type seam](https://github.com/eliottcassidy2000/math/blob/e3e499b6c5ba1289aa5ff5d0ee77fe00ad5c35c5/05-knowledge/results/euler_erdos151_separately_balanced_six_type_seam_20261212.md)
  preserves the mixed charge and gives the closed form at every
  balanced ratio; the compression preserves arbitrary ratios
  but need not supply a single universal closed formula.
- [Module sealing](https://github.com/eliottcassidy2000/math/blob/a7ba4b93025356f317b0b5969476f44559d15c07/05-knowledge/results/euler_erdos151_module_sealing_exact_weighted_compression_20261212.md)
  replaces a graph module by a weighted cost under an exact
  interface rule. Here the one-red diagonal is what makes the
  sampled representative an exact interface.
- [All-horizon Rule 30 repair](riemann_rule30_optimal_repair_all_horizons_height_matching_20261212.md)
  has a nearby distinction: which member of a fiber is retained
  can be optimized separately only when transfer costs depend
  on the inherited output; here it is the singleton same-type
  lower bound that licenses cloning.

The result concerns frozen full seams, not the general #151 theorem.
