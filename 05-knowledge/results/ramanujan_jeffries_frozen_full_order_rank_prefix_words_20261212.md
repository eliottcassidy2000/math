# Frozen dice: full-order control costs prefix words, not just CDF products

[Fermat's frozen-library theorem](fermat_jeffries_frozen_dice_extension_polytope_and_sharp_two_old_threshold_20261212.md) reads winner probabilities. Combine it with the [full-order shuffle dictionary](ramanujan_jeffries_full_order_shuffle_local_realizability_20261212.md): freeze n independent old dice, and vary only the face distribution of a newcomer *. For maximal group size r, maintaining all old order distributions, the exact number of newcomer degrees of freedom is

    sum_i rank M_i,

where the row of M_i at a face of old die i consists of **all ordered prefix subsequence counts** on other old dice, with distinct-letter words of length <=r-2. The counts are weighted for weighted old dice; an empty word contributes one. This is an exact block diagonal rank test.

Consequences:

* Full local control requires each old die to have at least D=sum_(k=0)^(r-2) binom(n-1,k) k! distinct face levels, not just the squarefree CDF-product bound for winner probabilities.
* For r=3, D=n is sharp for any n: n rounds of cyclically rotating the old order work for n>=3, and the word 0101 works for n=2.
* For three old dice and full four-player order data, **five faces per old die are necessary and sufficient for full affine rank**. The explicit old word `021020121010212` attains it.
* Full rank does **not** imply uniform extension. A six-face permutation-fair old library with full rank is given below, but its putative uniformly fair fourth die would have to put mass **-7/6** in one gap.

These statements are about positive variation around an available newcomer baseline, not about solving global order-law realizability or attaining all winner rankings from every prescribed fixed library.

## A gap-crossing formula

Use the earlier distinct-letter algebra, with extra generator Z for *. The frozen old face word has signature g. At gap j write g=P_j Q_j. A unit newcomer face in that gap appends the Z-dependent vector P_j Z Q_j to g. With several possible gaps, the full Z-dependent vector is the convex combination of their columns. Rational weights are fair by repeated faces (no ties between different dice), or by distinct rational labels in each gap. When choosing a library, its old integer labels may be spaced so each gap contains an integer; no change to old labels is needed to reuse an available integer in a gap.

Move across an i-face of weight t. The difference of the columns, right-multiplied by g^(-1), is exactly

    t Ad_(P_j) [X_i,Z].

Indeed the local difference is P_j((1+tX_i)Z-Z(1+tX_i))Q_after, and the extra factor (1-tX_i) after [X_i,Z] vanishes there except for its constant. The result is primitive and has support containing both i and *. Evaluate it on words ending in Z. In the expansion P_j [X_i,Z] P_j^(-1), no nonempty term of the right factor can occur in such a word, as that factor uses only old letters. The negative term -Z X_i likewise never ends in Z. Thus the only contributions end in iZ, and their coefficient at w iZ is t times the prefix count for w. All coefficients ending in Z are independent coordinates on the primitive space, by the nested bracket basis. The blocks for distinct i use disjoint final-old-letter coordinates, proving the rank sum.

For fixed old g the whole shuffle-compatible newcomer fiber is affine: the difference of two tables, right-multiplied by g^(-1), belongs to the primitive Z-space, since the Z-ideal squares to zero. With newcomer mass fixed to one, its dimension is nD. Consequently the hull has full relative dimension exactly if every M_i has rank D. At any newcomer mixture with strictly positive mass in every gap, full rank gives actual local control of this entire fiber: solve the linear gap system around that mixture, allowing small perturbations of either sign. At a rational baseline all small rational targets in that fiber are realized by rational masses. None of this places the uniform four-player law at the center of an arbitrary fixed hull.

## Two sharp rank schedules

When r=3, each row is a leading one followed by the prefix face counts of the n-1 other colors. Use once each cyclic rotation of the base order 0,1,...,n-1, in their natural order, as n successive rounds. For a fixed color i, from round t to t+1 the prefix-count difference is the all-ones vector minus e_t if t!=i, and twice the all-ones vector if t=i. If i=n-1, these n-1 differences give the matrix J-I (invertible for n>=3). Otherwise the twice-ones row and the n-2 available coordinate differences span. This proves the bound for all n, with n=2 checked separately.

When n=3,r=4, each face row reads (1, #j, #k, #jk, #kj) for the two other colors j,k. All three 5-column blocks have rank five on the stated 15-letter word. Six faces are also enough for a **permutation-fair old library** of full rank: take `012210120021201102`, the three-die construction from [Purcell](https://doi.org/10.1080/00029890.2024.2345576) in its word notation. Each old triple order has exactly 36 outcomes out of 216; every pair has 18 each way. No odd equal face count could center the old pair probabilities at one half.

## Exact obstruction to uniform extension

For the six-face word just given, let c_g(p) count the 216 old outcomes having four-player order p when the newcomer is inserted in gap g, numbering gaps from 0 below all old faces. Denote newcomer by 3 and the old colors by 0,1,2. These integer multipliers on order coordinates give a one-gap certificate:

    0213:29, 0231:-5, 0312:5, 0321:-5,
    1023:67, 1032:67, 1203:99, 1230:-3,
    1302:7, 1320:-3, 2013:-107, 2031:-77, 2103:-88.

All other coefficients are zero. Directly dotting this vector with c_g gives 108 at g=5 and zero at every other gap. A uniform fourth player would require each averaged c(p) to be 9, giving dot product -126. Thus gap 5 would need weight -126/108=-7/6. This prohibits exact uniform extension even with arbitrary nonnegative real face weights; allowing ties of face values between dice and changing how ties are resolved is a different model.

The example separates the open-set theorem for flexibly chosen dice from the fixed-library question. An open image need not contain the desired symmetric point.

## Replay

Checks the sharp three-player ranks through 40 old colors, both three-old word banks, the old permutation fairness, and the gap certificate in integers.

```js
const norm=x=>((x%101)+101)%101;
function rank(rows){
 const a=rows.map(r=>r.map(norm));let k=0;
 for(let j=0;j<(a[0]?.length??0)&&k<a.length;j++){
  let i=k;while(i<a.length&&!a[i][j])i++;if(i===a.length)continue;
  [a[k],a[i]]=[a[i],a[k]];
  for(let l=k+1;l<a.length;l++)if(a[l][j]){
   const p=a[k][j],q=a[l][j];
   for(let w=j;w<a[l].length;w++)a[l][w]=norm(p*a[l][w]-q*a[k][w]);
  }k++;
 }
 return k;
}
function bank(S){
 const layers=[[],[],[]],single=[0,0,0],pair=Array.from({length:3},()=>[0,0,0]),triple={};
 for(const a of S){
  const i=+a,[j,k]=[0,1,2].filter(x=>x!==i);
  layers[i].push([1,single[j],single[k],pair[j][k],pair[k][j]]);
  triple[String(j)+k+i]=(triple[String(j)+k+i]??0)+pair[j][k];
  triple[String(k)+j+i]=(triple[String(k)+j+i]??0)+pair[k][j];
  for(let j=0;j<3;j++)if(j!==i)pair[j][i]+=single[j];
  single[i]++;
 }
 return {ranks:layers.map(rank),single,pair,triple,layers};
}
const words=["021020121010212","012210120021201102"];
for(const p of words)if(bank(p).ranks.some(x=>x!==5))throw Error("rank");
const h=bank(words[1]);if(Object.keys(h.triple).length!==6||Object.values(h.triple).some(x=>x!==36))throw Error("not fair");
for(let d=3;d<=40;d++){
 const S=[];
 for(let t=0;t<d;t++)for(let j=0;j<d;j++)S.push((t+j)%d);
 const C=Array.from({length:d},()=>[]),mass=Array(d).fill(0);
 for(const i of S){
  C[i].push([1,...mass.filter((_,j)=>j!==i)]);
  mass[i]++;
 }
 if(C.some(p=>rank(p)!==d))throw Error("cyclic rank");
}
const w="012210120021201102",F=6;
const ind=Array.from({length:3},(_,i)=>Array.from(w).flatMap((x,j)=>+x===i?[j]:[]));
const P=[];
function gen(x){if(x.length===4){P.push(x);return;}for(let j=0;j<4;j++)if(!x.includes(j))gen(x+j);}
gen("");
const C=Array.from({length:19},(_,g)=>{
 const c=Object.fromEntries(P.map(p=>[p,0]));
 for(const a of ind[0])for(const b of ind[1])for(const d of ind[2]){
  const ord=[2*a+1,2*b+1,2*d+1,2*g];
  c[[0,1,2,3].sort((u,v)=>ord[u]-ord[v]).join("")]++;
 }return P.map(x=>c[x]);
});
const b={"0213":29,"0231":-5,"0312":5,"0321":-5,"1023":67,"1032":67,"1203":99,"1230":-3,"1302":7,"1320":-3,"2013":-107,"2031":-77,"2103":-88};
const y=P.map(x=>b[x]??0);
for(let g=0;g<19;g++)if(C[g].reduce((s,x,i)=>s+x*y[i],0)!==(g===5?108:0))throw Error("dual gap");
if(9*y.reduce((s,x)=>s+x,0)!==-126)throw Error("dual fair target");
console.log({threeOldRanks:words.map(w=>bank(w).ranks),cyclicRange:[3,40],requiredGapFive:"-7/6"});
```
