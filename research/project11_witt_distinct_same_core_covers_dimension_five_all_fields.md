# Distinct optimum Witt covers with the same core in vector dimension five

**Theorem.** In PG(4,q), for every prime power q, there are two disjoint minimum onefold line covers whose unique surplus point is the same prescribed point p. Their union is a distinct minimum twofold line cover, with all 2q extra incidences at p. The random-relabeling construction below has success probability at least 1/[(q²+1)(q²+q+1)].

This closes the dimension-five same-core case left open in [the larger-field shape and distinct realization analysis](https://github.com/eliottcassidy2000/math/blob/cbff8f6b3852ca4df78c3afc81fde16d3c100ffc/research/project11-witt-twofold-surplus-shapes-distinct-realization.md). As there, this is a fixed effective Witt chart with genuine codimension-two punctures and whole-puncture deletion, not a lift across the actual arithmetic places.

## Cover and two conditioned orbit counts

Write the ambient vector space as X⊕Y, with dim X=2 and dim Y=3. Choose p⊂Y, identify Y with F_(q³), and identify X with a named two-dimensional F_q-subspace of F_(q³). The q³ graph lines x↦wx for w∈F_(q³) partition the points outside Y: on any x≠0 there is a unique w taking x to the specified y. Inside Y take all q+1 lines through p. This cover C has q³+q+1 lines, every point is covered once except that p is covered q+1 times. Its optimality and the twofold lower bound at this odd dimension are inherited from [the multiset budget](https://github.com/eliottcassidy2000/math/blob/25ba377b1395ffc05f8821e2acda086e2afd68e5/research/project11-witt-line-obstructions-arbitrary-deletions.md).

Let g be uniform in the stabilizer of p, and Z = number of lines in C∩gC. Set
```
G = (q²+1)(q²+q+1).
```
There are (q+1)(q²+1) lines through p and q²G lines not through p. The stabilizer acts transitively on each type. The first-moment formula is therefore
```
E[Z] = (q+1)² / ((q+1)(q²+1)) + q⁶ / (q²G)
     = 1 + q/G.
```
The unconditional first moment alone is just too large.

Now keep the rare alignment event E={gY=Y}, of probability 1/G: the number of vector three-spaces through p equals the number of vector two-spaces in a four-dimensional quotient. On this event the q+1 core-pencil lines coincide. Also the stabilizer of (p,Y) acts transitively on all q⁶ lines disjoint from Y. In X⊕Y coordinates each is a graph of an arbitrary linear map X→Y, and translating the graph by such a map is an allowed unipotent. Thus the expected intersection of the two q³ graph families **given E** is exactly 1. In particular
```
E[(Z−1)_+ ; E] = (q+1)/G.
```
For any nonnegative integer Z, P(Z=0)=1−E[Z]+E[(Z−1)_+]. Keeping just the alignment event on the last term therefore gives
```
P(Z=0) ≥ −q/G + (q+1)/G = 1/G.
```
This pays the entire unconditional overage without ever moving the core. No assumption that graph overlaps follow an independent or Poisson law is used.

The positive probability supplies distinct optimal same-core covers in dimension five for every q. The usual two-disjoint-graph-family extension by two dimensions preserves that common core, so the result also gives the shape in every odd vector dimension at least five. The plane gap remains different: a single point cannot take degree 2q+2 among distinct lines there. More generally the distinct projective-plane question is dual to the classical double-blocking problem (see [Héger and Nagy](https://doi.org/10.1016/j.ejc.2019.01.004)); the statement above does not give its optimum.

## Marked comparison with the degree-seven Fano tests

[Riemann's two Fano omission families](https://github.com/eliottcassidy2000/math/blob/6e71d89f694fe2920fe5c4d7d48236d21f09b368/research/project11_degree7_three_omissions_partial_descent_exact_census.md) are disjoint for a fixed actual dual packet because the two sets of allowed ratios are disjoint, even when both candidate readings have the same dimension. Here the important stratification is instead whether the entire three-space Y returns. Identical core counts do not imply independent line overlaps; the rare aligned fiber has the opposite effect and is precisely what forces a disjoint choice elsewhere. Compare [the Witt puncture versus rank-loss problem](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/witt-shared-mark-blocking-spread.md) and [the valuation/annihilator translation](https://github.com/eliottcassidy2000/translations/blob/main/project11/subfield-valuation-bank-vs-cyclic-annihilator-bank.md): here we keep the actual chart and condition on the actual subspace, not just its rank or a surviving direction flag.

Three additional archive checks:
- [October norm-seven Campedelli faces](https://github.com/eliottcassidy2000/math/blob/6b54e60825c6d1df286699fee37db42239948211/05-knowledge/results/six_seven_gale_cube_20261025/NORM_SEVEN_CONTINUATION.md): writing out the actual residues retains which face system belongs to which branch labeling. A shared seven-point cardinality is no dictionary between the two present models.
- [October paired black quadrilateral construction](https://github.com/eliottcassidy2000/math/blob/7d65084ca294730fbe42973f61490049c4b88bba/05-knowledge/results/paired_black_bridges_order_nine_20261020/construct_black_quadrilaterals.py): the paired quotient structure is certified by exact labeled counts, not by counting unspecified representatives. Our finite replay likewise verifies literal line sets in a named basis.
- [November forced tournament exit](https://github.com/eliottcassidy2000/math/blob/7d65084ca294730fbe42973f61490049c4b88bba/session212/cycle-bridge/PROOF.md): the counted path-to-cycle correspondence needs the marked gate to survive; conditioning on Y has a different concrete role here, preserving graph-transitivity. Neither creates an arithmetic gluing map.

## Replay for prime q≤11

The analytic proof includes nonprime finite fields. This independent fixture constructs the graph covers and finds labeled, disjoint stabilizer images for the listed prime fields. It is a witness search, not an estimate of the probability bound.

~~~js
function run(q){
const mod=x=>(x%q+q)%q;
function reduce(rows){let R=rows.map(x=>x.slice()),i=0;
 for(let j=0;j<5&&i<R.length;j++){
  let p=R.findIndex((x,k)=>k>=i&&x[j]);if(p<0)continue;[R[i],R[p]]=[R[p],R[i]];
  let a=R[i][j];for(let m=1;m<q;m++)if(mod(a*m)===1){R[i]=R[i].map(x=>mod(x*m));break;}
  for(let k=0;k<R.length;k++)if(k!==i){let m=R[k][j];R[k]=R[k].map((x,h)=>mod(x-m*R[i][h]));}
  i++;
 }
 return R;
}
const e=(i)=>Array.from({length:5},(_,j)=>+(i===j));
let f;outer:for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=1;c<q;c++){if(Array.from({length:q},(_,x)=>mod(x*x*x+a*x*x+b*x+c)).every(Boolean)){f=[a,b,c];break outer;}}
let K=[];
for(let u=0;u<q;u++)for(let v=0;v<q;v++)for(let w=0;w<q;w++)K.push([[1,0,u,v,w],[0,1,mod(-f[2]*w),mod(u-f[1]*w),mod(v-f[0]*w)]]);
for(let k=0;k<q;k++)K.push([e(2),[0,0,0,1,k]]);K.push([e(2),e(4)]);
const key=R=>reduce(R).flat().join(',');
const keys=new Set(K.map(key));
let seed=1487213;
function rand(){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return Math.floor(seed*q/4294967296);}
const mul=(u,M)=>e(0).map((_,j)=>mod(u.reduce((z,a,i)=>z+a*M[i][j],0)));
let B;
for(let t=1;t<=50000;t++){
 const M=e(0).map((_,i)=>i===2?e(2):e(0).map(rand));
 if(reduce(M).some((row,i)=>row[i]!==1))continue;
 B=K.map(R=>R.map(u=>mul(u,M)));if(B.some(R=>keys.has(key(R))))continue;
 return {q,trials:t,polynomial:f,M,size:K.length};
}
throw Error(q);
}
console.log([2,3,5,7,11].map(run));
~~~
