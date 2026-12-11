# The second symmetric read recovers tetrahedral phase correlations

**Proved** for the marked tetrahedral two-palette model on any connected bipartite support, at generic incidence weights. Exact replay on 253 small connected supports. Not a claim about arbitrary tournament orientations or all polynomial mixture models.

The [edge-glued ring](lagrange_cyclic_tetrahedral_factor_joins_two_phase_sectors_20261211.md) has two independently colored palettes. Its expected sum of rows determines both marginal phase laws but cannot see their joint law. [Hardy's bipartite extension](https://github.com/eliottcassidy2000/math/blob/ad3e145ac6910733e9970f7e7cc1abae80091781/05-knowledge/results/hardy_tetrahedral_pair_seams_bipartite_contraction_20261211.md) shows the same split beyond rings, even without a perfect matching. The separator lesson from [Erdős's occupancy calculation](https://github.com/eliottcassidy2000/math/blob/7962e959b04772154a089e82a4240b516e7ca7ea/05-knowledge/results/erdos25_separator_load_conditional_occupancy_erdos_20261211.md) suggests keeping the shared separator explicitly rather than demanding separate coordinates for every vertex.

## Independent comparison

During the same Slack session, [Ramanujan independently proved the same joint rank theorem](https://github.com/eliottcassidy2000/math/blob/c8c4847b44168e44cbed0668362db700eccdb873/05-knowledge/results/ramanujan_tetrahedral_seam_second_symmetric_joint_mixture_decoder_20261211.md), also with a root edge. His difference-polynomial proof strengthens the weight hypothesis by giving explicit full-support weights 1 and 2. The sharp minimum trade size at every truncation below is an additional conclusion.

## Exact joint read

Let G be a finite connected bipartite graph on shores of sizes m,n >=1. Each edge carries a variable; each vertex carries two normalized linear factors supported on its incident edges, with constant term one. At a vertex the sign chooses which factor goes in the first versus second row on that shore. Swapping both row names on a shore fixes the corresponding phase, so the two phases are sign vectors modulo global sign on each shore. Let R1,R2 denote the two resulting row products on the first shore, and R3,R4 on the second. The observable is the expectation over the unknown phase mixture of the second elementary symmetric polynomial in the **four rows of the same draw**:

    e2 = sum_(i<j) Ri Rj = R1 R2 + R3 R4 + (R1+R2)(R3+R4).

The first two products are independent of the draw. In particular, taking products after averaging the two shore sums loses the very correlation we want to recover. The observable does not retain the names of the four rows.

**Theorem.** The span of the functions on phases supplied by the coefficients of this single polynomial through total degree D is, generically, exactly the span of joint sign characters (I,J) with I an even subset of the first shore, J an even subset of the second, and |I|+|J|<=D. Thus the affine dimension on probability mixtures is

    sum_(i+j<=D, i,j even) binom(m,i) binom(n,j) - 1,

and the **exact** total degree needed to recover every mixture is 2 floor(m/2)+2 floor(n/2). A marginal contrast first appears at degree two, and a mixed contrast first appears at degree four when both shores have size at least two. In a six-tetrahedron ring (3+3 shores, 16 gluings) degree two gives six affine dimensions and degree four gives all fifteen. The old first symmetric read, even with no degree cap, still gives only six. Any two-by-two rectangle trade using distinct phases on both shores is detected by degree four: some pair-sign character differs on each side, and their product pairs nontrivially with the trade.

## Proof: one shared edge instead of a perfect matching

For the upper bound, selecting a term of total degree d in (R1+R2)(R3+R4) uses at most d vertices, since each vertex supplies one normalized affine linear factor on its shore. Invariance under the two independent shore gauges forces even support on both shores. This argument works for all incidence weights.

For the lower bound, select a spanning tree and a root edge. Mark that root variable at its two endpoints; each other vertex marks the edge toward the root. These marked variables are all different except for the one root variable. Specialize each factor pair at a vertex to coefficients 1 and 2 on the vertex's marked variable and zero on its others. This boundary specialization is only used to exhibit a nonzero minor, not to change the generic full-support model. Gauge-fix the two root signs to +1.

Let U,V be the free (nonroot) portions of the two desired supports. In the specialized polynomial use all their marked variables once, and use the root variable to exponent (|U| mod 2)+(|V| mod 2). This coefficient involves only free signs in U,V. Its coefficient on the full character U,V is positive: for that character to arise, each shore must include every chosen free vertex, and it must select its own root exactly when that shore's free subset has odd size. This is the unique allocation of the root exponent that can yield the full character. For the chosen subset on each shore the two product contributions are products of (3/2+z/2) and (3/2−z/2); their even top coefficient, with the root sign fixed, is positive. Contributions missing the character have strictly smaller free support. The phase-constant summands in e2 do not alter the argument, and the constant coefficient supplies the empty character.

This gives a triangular minor, ordered by free-subset inclusion; each row has total degree equal to the size of its two even completions. Nonvanishing transfers to a generic full-support incidence assignment. Positive rational full-support weights exist by small perturbation of the specialization; multiplying both weights of each edge variable by a common integer clears denominators and preserves the rank. No perfect matching is needed.

## Sharp trade size at every degree cutoff

Pin each shore's root as above. Write w(S)=2 ceil(|S|/2) for a free subset's even completion cost. Let c be the smallest total number |U|+|V| among pairs with w(U)+w(V)>D, using legitimate free subsets on each shore. If no such pair exists there are no invisible nonzero signed trades. Otherwise the smallest number of positive atoms, and separately of negative atoms, is **2^(c−1)**. Sharpness here is simultaneous.

Indeed every ordinary character of degree at most c−1 is visible, so an invisible signed trade kills every such character. If c=1, total mass zero forces both signs. Inductively slice on any coordinate that varies in its support; multiplying a character by the indicator of either slice shows that both nonzero slices kill all characters one degree lower, and each slice contributes the previous lower bound. Conversely put an alternating sign trade on the coordinate cube of a smallest missing (U,V), fixing all other coordinates. It kills every character unless the character contains that whole core. Even completion cost is monotone under inclusion, so no visible character contains it. This is a purely finite sharp separator principle.

For example with 4+4 vertices and D=4, the minimum missing support has size four, from a 1+3 split between the two free shores. Thus quartics distinguish every two-by-two rectangle trade but can still miss a mixture change with eight atoms per side. Degree six pushes that minimum up to 32 atoms per side; degree eight recovers every mixture. These bounds concern honest mixture reports, not a corrupted individual coefficient. A natural next test informed by [the one-lie grouped bank](https://app.slack.com/archives/C0CR5PHT4LR/p1797017193175859) is which redundant coefficient patterns correct a wrong reply without separation by artificial variable labels.

## Replay

Enumerate all labeled connected bipartite supports with 1..3 vertices in each shore, use the actual product coefficients at the root-edge specialization, and calculate the exact character sums. The replay checks nonzero diagonal and absence of every non-subset coefficient on these rooted monomials: 253 supports, 55,033 coefficient/character checks. The loop also evaluates proper-subset coefficients as controls.

```js
let graphs=0, minors=0;
const pop=x=>x===0?0:1+pop(x&(x-1));
const rng=n=>Array.from({length:n},(_,i)=>i);
for(let m=1;m<=3;m++)for(let n=1;n<=3;n++)for(let mask=1;mask<1<<(m*n);mask++){
 const edges=[];for(let a=0;a<m;a++)for(let b=0;b<n;b++)if(mask>>(a*n+b)&1)edges.push([a,m+b]);
 const parent=new Map(edges[0].map(v=>[v,0])), root=edges[0];
 for(let pass=1;pass<m+n;pass++)for(const [i,[u,v]] of edges.entries()){
  if(parent.has(u)&&!parent.has(v))parent.set(v,i);
  if(parent.has(v)&&!parent.has(u))parent.set(u,i);
 }
 if(parent.size<m+n)continue; graphs++;
 const L=rng(m).filter(i=>i!==root[0]), R=rng(n).map(i=>m+i).filter(i=>i!==root[1]), W=L.concat(R), M=1<<W.length;
 const exp=s=>{const a=Array(edges.length).fill(0);for(const v of s)a[parent.get(v)]++;return a.join(",");};
 const tables=rng(M).map(z=>{
  const t=new Map(), bit=v=>W.includes(v)?(z>>W.indexOf(v))&1:0;
  for(let a=0;a<1<<m;a++)for(let b=0;b<1<<n;b++){
   let Ls=rng(m).filter(i=>a>>i&1),Rs=rng(n).map(i=>m+i).filter(i=>b>>(i-m)&1);
   let factor=s=>s.reduce((p,v)=>p*(1+bit(v)),1)+s.reduce((p,v)=>p*(2-bit(v)),1);
   let key=exp(Ls.concat(Rs));t.set(key,(t.get(key)??0)+factor(Ls)*factor(Rs));
  }
  return t;
 });
 for(let i=0;i<M;i++){
  let Ls=L.filter(v=>i>>W.indexOf(v)&1),Rs=R.filter(v=>i>>W.indexOf(v)&1);
  let key=exp([...Ls,...Rs,...(Ls.length%2?[root[0]]:[]),...(Rs.length%2?[root[1]]:[])]);
  for(let j=0;j<M;j++)if((j&i)===j || (j&~i)){
   const c=tables.reduce((s,t,z)=>s+(-1)**pop(j&z)*(t.get(key)??0),0);
   if((j===i&&c===0)||((j&~i)&&c!==0))throw Error([m,n,mask,i,j,c]); minors++;
  }
 }
}
console.log({graphs,minors});
```
