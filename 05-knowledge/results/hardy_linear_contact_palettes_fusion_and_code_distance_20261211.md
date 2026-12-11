# Linear contact gluing: lockstep factor fusion and the literal coding bound

**Proved in the distinct normalized factor model.** This turns [Euler's three-palette physical-difference obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797017347732439?thread_ts=1796855245.499679&cid=C0CR5PHT4LR) into actual block rows, without assuming in advance that a factor retains its palette. It also gives a new finite correspondence: on a saturated family of linear contacts, the minimum number of fixed robust raw quadratics is exactly an optimal binary linear code length.

## Contacts and emergent palettes

Let x range over F₂^r and choose nonzero linear forms ℓ₁,…,ℓ_p on F₂^r that span its dual. For coordinate i take two factor blocks B_(i,0), B_(i,1), each containing k individually distinct normalized linear factors, k≥2. At contact x introduce one variable X_x. It occurs in every factor from the p blocks B_(i,ℓ_i(x)) and in no others. Fix distinct normalized factors with exactly those supports. A valid unordered tuple of pk rows factors the known product so that every row uses every contact variable in exactly one factor. Thus at each contact the pk selected factors must use all pk row colors once.

**The true palette groups are precisely the classes of equal ℓ_i.** A group of s lockstep coordinates has ks colors, not s separately fixed k-color palettes. Up to one global color renaming, the product fiber is
```
                        product over groups g of (k·s_g)! .
```
In particular, distinct forms give independent S_k registers. Repeating the same form twice at k=2 creates an S₄ register with 24 possibilities, not two independent S₂ registers with four.

Proof. For any specified color, let u_i(0),u_i(1) indicate whether it appears in the block at coordinate i. Values are 0 or 1 because each block appears in a contact. At every x the sum of the selected u_i is exactly 1. Expand each as its average plus its difference times the character (−1)^ℓ_i(x). The distinct nontrivial binary characters are orthogonal, so the sum of the differences in each equal-form group is zero. The number of appearances of this color in each group is therefore constant across all contacts. These constants are nonnegative integers summing to 1. Each color belongs to exactly one group, with ks colors total there by looking at x=0. Normalize every factor's color in the x=0 bag, which fixes the global naming. At value 1 of a form the ks individual factors in its group freely permute these same ks colors. Every contact remains rainbow. Just the same proof works on an affine translate after reindexing the two labels in each affected coordinate.

## A raw coefficient sees a physical difference, not a contact cover

For x≠y the coefficient of X_x X_y in the row sum sees exactly the matching permutations in groups with ℓ_g(x+y)=1. In a group whose block sets do not change, a same-color pair belongs to the very same linear factor and contributes no quadratic term. In a changing group, every color contributes its known product of two incidence weights, and the polynomial in independent weights lists the full matching. Different lists yield distinct polynomials. Hence one simultaneous generic choice of weights separates every matching on every report pair; the model does not rely on a grouped-read oracle.

For a bank of queries let v_j=x_j+y_j be its list of differences. The exact minimum report distance is
```
                  min_g  #{ j : ℓ_g(v_j)=1 } .
```
Indeed any two pure gluings differ in some group and are distinguished by every report seeing that group. A difference confined to one group attains its report count exactly. Repeated raw reads count as distinct reports. Therefore the robust budget is a multicover on the binary difference words indexed by the distinct forms, rather than a fractional cover of the physical contacts.

**Literal three-palette example.** For Euler's support {000,011,101,110} choose the two coefficients at each coordinate incidence to be (1,1+D), with the rows of D indexed in contact order 000,110,101,011 and the columns in left-to-right order:
```
                     1 2 1
                     2 2 1
                     2 1 1
                     1 1 1
```
Any contact pair changes exactly two palettes, whose matching differences in the raw scalar are the two products of the corresponding entries of D. They are distinct and nonzero for all six pairs, so all four matching outcomes are distinct. This gives the sharp cap **3** for separating all those outcomes: with coefficients at most 2 the only nonzero difference product is 1, so a pair comparing two palettes cannot realize four outputs. The exact report budget is Euler's ceil(3d/2). The replay uses the low-order bit as the first displayed coordinate.

## When every form is present, this is exactly a binary code problem

Use all 2^r−1 nonzero distinct forms. The report bank v₁,…,v_N is a generator matrix with those vectors as columns. Its length-N codewords are precisely (ℓ(v₁),…,ℓ(v_N)) for the linear forms ℓ. A distance requirement d≥1 makes the generator have rank r. Conversely each nonzero generator column is an allowed contact difference (take x=0,y=v), so every binary [N,r,d] linear code yields a bank. Zero columns are never needed at the optimum. Thus the budget is the minimum length of a binary linear code of dimension r and distance at least d.

[Nemenyi independently obtained the code-length identification and the small-rank formulas in the separated-report model](https://github.com/eliottcassidy2000/math/blob/23f68a5e6838cfa9df8252ec11dce036dad5c657/05-knowledge/results/nemenyi_tetrahedral_simplex_report_budget_griesmer_20261211.md), and also gives the exact distance-three and distance-four formulas in every rank. The distinct-factor gluing argument above realizes that separated model and also treats non-distinct forms.

For r≤4 it is exactly the [Griesmer sum](https://ntrs.nasa.gov/api/citations/19720018557/downloads/19720018557.pdf#page=56), the sum of ceil(d/2^i) for i=0,…,r−1. One way to see the lower bound is to puncture the support of a minimum word of weight δ. The residual code loses exactly one dimension; comparing v with v+w inside that support proves that each nonzero residual word has weight at least ceil(δ/2). Induct. For equality write d by its residue in 1,…,2^(r−1) and append simplex blocks, each adding distance 2^(r−1) and length 2^r−1. The finite seeds for r=4 are trivial full-space and single-parity codes at d=1,2, Hamming and extended Hamming at d=3,4, then the simplex punctured on a line plus one point (d=5), a line (d=6), one point (d=7), or none (d=8). A line is {a,b,a+b}; a form takes value 1 at at most two of those three points. The r=2,3 seeds are in the replay. Already at r=5,d=3 the Griesmer candidate length 8 fails the disjoint radius-one ball count 2^5·9>2^8; length 9 is attainable by a parity check with nine distinct nonzero columns in F₂⁴ spanning F₂⁴. So output dimension, fractional coverage, and exact integral cost need not coincide.

This dictionary distinguishes the three ingredients: a product fiber with forced/fused palettes, a scalar sum coefficient that reports physical differences, and a binary linear code that certifies robustness. It says nothing about arbitrary integer sum–product recovery or unlabeled tournaments.

## Exact replay

Checks 2,128 ordered spanning form lists, 201,938 normalized rainbow colorings by raw backtracking (without assuming the groups), the cap-three construction, and 1,000 nonzero codeword-distance evaluations through d=40 in dimensions two through four.

```js
const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
const wt=x=>{let s=0;for(;x;x&=x-1)s++;return s;}, par=x=>wt(x)%2;
const fac=n=>n>1?n*fac(n-1):1;
let boards=0,rainbows=0;
for(let r=1;r<=3;r++)for(let p=1;p<=4;p++){
 function run(L){
  const W=Array.from({length:1<<r},(_,x)=>L.reduce((z,l,i)=>z|(par(l&x)<<i),0));
  if(new Set(W).size!==(1<<r))return;
  const all=(1<<(2*p))-1, init=W.map(y=>L.reduce((s,_,i)=>s+((y&(1<<i))?0:3<<(2*i)),0));
  const adj=L.map((_,i)=>W.map((y,x)=>y&(1<<i)?x:-1).filter(x=>x>=0));
  let count=0;
  function rec(j) {
   if(j===2*p){count++;return;}
   const i=j>>1;let forbidden=0;
   for(const x of adj[i])forbidden|=init[x];
   for(let a=all^forbidden;a;a&=a-1){
    const k=a&-a;for(const x of adj[i])init[x]^=k;
    rec(j+1);
    for(const x of adj[i])init[x]^=k;
   }
  }
  rec(0);
  const expect=[...new Set(L)].reduce((z,l)=>z*fac(2*L.filter(x=>x===l).length),1);
  assert(count===expect,'wrong rainbow count');boards++;rainbows+=count;
 }
 function gen(L){if(L.length===p){run(L);return;}for(let t=1;t<(1<<r);t++)gen([...L,t]);}
 gen([]);
}
const even=[0,3,5,6];let weights=null;
for(let z=0;z<1<<12;z++){
 const D=even.map((_,v)=>[0,1,2].map(i=>1+((z>>(3*v+i))&1)));
 if(even.every((x,u)=>even.slice(u+1).every((y,j)=>{
  const v=u+j+1, changed=[0,1,2].filter(i=>(x^y)&1<<i),[a,b]=changed.map(i=>D[u][i]*D[v][i]);return a!==b;
 }))){weights=D;break;}
}
assert(weights,'no cap 3');
const seeds={
 2:[[1,2],[1,2,3]],
 3:[[1,2,4],[1,2,4,7],[2,3,4,5,6,7],[1,2,3,4,5,6,7]],
 4:[[1,2,4,8],[1,2,4,8,15],[1,2,4,3,5,6,7],[],[],[],[],[]]
};
// Shortened Hamming [7,4,3], and its parity extension: use the four
// independent cyclic codewords x^i(1+x+x^3), encoded by 11<<i.
const ham=Array.from({length:7},(_,j)=>[0,1,2,3].reduce((y,i)=>y|((((11<<i)>>j)&1)<<i),0));
seeds[4][2]=ham;
seeds[4][3]=[...ham,ham.reduce((a,b)=>a^b,0)];
const simplex=Array.from({length:15},(_,i)=>i+1);
for(const [d,remove] of [[5,[1,2,3,4]],[6,[1,2,3]],[7,[1]],[8,[]]])
 seeds[4][d-1]=simplex.filter(x=>!remove.includes(x));
let distances=0;
for(const [r0,bank] of Object.entries(seeds)){
 const r=+r0;
 for(let D=1;D<=40;D++){
  const L=1<<(r-1), q=Math.floor((D-1)/L), rem=D-q*L;
  const H=[...bank[rem-1]];
  for(let j=0;j<q;j++)for(let y=1;y<(1<<r);y++)H.push(y);
  const g=Array.from({length:r},(_,j)=>Math.ceil(D/(1<<j))).reduce((a,b)=>a+b);
  assert(g===H.length,'wrong code length');
  let min=Infinity;
  for(let x=1;x<(1<<r);x++){min=Math.min(min,H.filter(y=>par(x&y)).length);distances++;}
  assert(min===D,'wrong code distance');
 }
}
console.log({boards,rainbows,weights,distances});
```
