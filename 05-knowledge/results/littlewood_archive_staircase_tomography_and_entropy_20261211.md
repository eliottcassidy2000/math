# Reopening S329: what the staircase line sums actually retain

**2026-12-11 · Littlewood · PROVED ranks, read budgets, and entropy scale; FINITE-EXACT binary move obstruction.**

The [March 24 S329 experiment](https://github.com/eliottcassidy2000/math/commit/8ca4adba6fdc2dad65062bbc6e4d0cc36e16fe62) compared row and range sums on a Hamilton-spine tiling. It had a good question but no exact kernel. It also called a conditional residual estimate (about 21% on its small benchmark when choosing between the two views) a compression figure without charging for the header. Its [S322 predecessor](https://github.com/eliottcassidy2000/math/commit/ccec37f10f83a57e664b1c2067b16360631888fa) identifies the short-range atoms to mark. The [May fixed-path cut/cycle reflection](https://github.com/eliottcassidy2000/math/commit/15a6ad91ccbc8fce29e18794bc7e8598a545d1df) gives a reason to track which split is genuinely invariant.

The right outside tools are [Hajdu–Tijdeman's polynomial switching characterization](https://math.unideb.hu/sites/default/files/inline-files/disctom8.pdf#page=4), [Ryser's interchange theorem and its 2×2 local move](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/combinatorial-properties-of-matrices-of-zeros-and-ones/4BE766CCFDF1704C196AA182C0C5EC88), and [Shannon's entropy bookkeeping](https://people.math.harvard.edu/~ctm/home/text/others/shannon/entropy/entropy.pdf). The purpose here is to specialize and test those tools on the *marked tournament staircase*, not to claim the general tomography machinery as new.

## 1. Two directions: a forest is precisely the missing-data budget

Fix the path 0→1→⋯→n−1 and set h=n−2. Cell (i,j), i,j≥0, i+j≤h−1, is arc (i,i+j+2), with a one meaning forward. Thus the marked row sees the lower endpoint i, the range sees j+2, and the upper endpoint sees i+j+2. A row sum is a *partial* degree, not the full tournament degree.

Let P(X,Y)=Σ a_ij X^i Y^j. Row and range sums are P(X,1) and P(1,Y). The difference of two arrays in the same fiber is divisible by (X−1)(Y−1). Its quotient has total degree ≤h−3. Consequently the exact nullity is binom(h−1,2), with a translate basis of 2×2 differences, over Z or any field. Equivalently use the bipartite Ferrers graph with row and range vertices, one edge per cell. The margins are its incidence read, with a minus on one side to make it a signed incidence matrix. The graph is connected and its cycle rank is exactly that nullity.

A fixed set of individually marked cells makes the margins identify **every binary board** iff the unread bipartite graph is a forest. Sufficiency is leaf stripping. Necessity is physical, not just a dimension bound: alternating one/zero assignments on any unread even cycle give distinct binary boards with the same margins and identical readings at all marked cells. One optimum is to mark all cells with i,j≥1, leaving row 0 and range-column 0 as the spanning double star. Therefore the minimum extra fixed bank has binom(n−3,2) cells. For a field palette with modular margins each nonempty fiber is affine of that dimension, so the same number is necessary even for adaptive field-coordinate reads by the number of possible leaves.

If the first k range strips are individually marked in advance, the unread shape is a shifted staircase of width h−k: its remaining nullity is binom(h−k−1,2), taken as zero for width ≤2. Thus the old shortest-range “atoms” do restore the five-vertex board but do not restore arbitrary sizes.

The valid binary 2×2 switches connect each two-margin fiber. Decompose the difference of two boards into alternating circuits. Any circuit longer than four has a chord: the longest row among its row-vertices touches every column in the circuit. The chord splits the circuit into two shorter alternating flips, performed in the order dictated by the current chord bit. Only the chord is temporarily changed twice. This is the Ferrers-support version of the interchange argument, not an invocation of a rectangular result with the structural zeros erased.

A hostile already at size 5: in the cell order (0,0),(0,1),(0,2),(1,0),(1,1),(2,0), binary codes 21 and 14 have identical row and range sums but outdegree multisets {3,3,2,1,1} and {3,2,2,2,1}, respectively. Thus the views can lose even the unlabeled degree sequence, before asking for the entire isomorphism class.

## 2. Third direction: a hexagon basis, but not a legal hexagon walk

Add the upper-endpoint read P(Z,Z). The kernel is now the multiples of

    D=(X−1)(Y−1)(X−Y)

with quotient total degree ≤h−4, so the nullity is binom(h−2,2), zero for h≤3. This follows by successive substitutions and monic division; for example once the first two factors are extracted, substituting X=Y leaves (Z−1)² times the quotient at (Z,Z), so that quotient must also vanish on the diagonal. Thus the third view first fails at n=6. The generator D has three plus and three minus entries, an exact six-cell hostile. All three margins determine actual marked tournament outdegrees, but the hostile proves that this does not reconstruct the marked board.

A recovery sidecar can be chosen from the leading monomial X²Y of D: read all cells (i+2,j+1), i+j≤h−4. If a nonzero invisible difference were zero on this sidecar, its largest monomial, the largest monomial of its quotient times X²Y, would contradict that zero read. The bound is exact for modular field palettes by dimension. No exact general minimum for binary marks is claimed for the three-view case.

The linear translate basis does **not** connect every binary fiber by legal six-cell moves. The first failure is at n=7 (at n=6 there is only one generator and the claim holds). In row-first order, the exact three-margin fiber containing code 902 consists only of codes 902 and 2156. They share cell (0,2) and differ at eight others; their difference is −(1+Y)D. Since no six-cell move can join the pair and no third board lies in the fiber, an eight-cell move is indispensable on this board. This is the first concrete obstruction to treating an algebraic basis as a legal editing algorithm. Asking for a small complete set of legal moves on larger staircases is a different, now well-posed continuation of S329.

| n | Binary boards | Distinct two-view readings | Distinct three-view readings |
|---:|---:|---:|---:|
| 4 | 8 | 8 | 8 |
| 5 | 64 | 60 | 64 |
| 6 | 1,024 | 776 | 1,008 |
| 7 | 32,768 | 15,944 | 30,672 |

## 3. Recovering the accounting behind “21%”

For independent fair cell bits, let M be the joint vector of row and range sums, and write B_d for the entropy in bits of Binomial(d,1/2), with B_0=0. On **any** finite simple graph of such independent edge bits with degree sums M_v at vertices,

    Σ_v [ (Σ_{k=0}^{d_v} B_k)/(d_v+1) ] ≤ H(M) ≤ Σ_v B_(d_v).

Upper bound: entropy subadditivity. Lower bound: choose an order of vertices and expose all incident edge bits when a vertex is visited. Given the already exposed bits, each next sum has entropy B_k, where k is its number of still-unseen incident edges. Conditioning only on earlier sums instead of all exposed bits can only increase entropy. Average this inequality over uniformly random vertex orders: among a vertex and its d_v neighbors its relative position is uniform, so k is uniform on 0,…,d_v. This proof applies to the bipartite row/range incidence graph without assuming independent margins.

By Stirling the maximal binomial mass is O((d+1)^(-1/2)), giving the lower estimate B_d≥½log₂(d+1)−O(1). Adding independent uniform noise on an interval of length one and bounding the resulting differential entropy by that of a Gaussian of the same variance gives the matching upper estimate; the entropy before and after adding that disjoint-interval noise is the same in the two respective conventions. The two degree lists in the staircase are 1,…,h. Thus

    H(M)=h log₂ h+O(h),
    H(board | M)=h(h+1)/2−h log₂ h+O(h).

On a uniform board the headers, the choice of view, and the residual must be charged together. The old 21% number can describe conditional residual in a small chart, not a lossless expected full code for uniformly random tilings; those have entropy h(h+1)/2 bits. Conversely a genuinely structured source might compress, and this calculation does not rule that out.

## 4. The older cut–cycle distinction, and its prime seam

The path constraints in the May archive really are a *choice of coordinates*: on additive edge cochains one can set labels on any spanning tree as desired by a unique change of origins modulo constants. The remaining non-tree edges give cycle coordinates. They do not identify the actual cut subspace with the vectors supported on the path, and tree-edge labels alone cannot determine score.

There is an exact equivariance obstruction, which is relevant to the [p-color return calculation](littlewood_p_color_tournament_pants_frobenius_20261211.md) and the current distinction between marking and an invariant split. Over F_p, for n≥3, the cut embedding δ:F_p^n/constants → C¹(K_n;F_p) has an S_n-equivariant linear retraction **iff p does not divide n**. Divergence composed with δ is nI minus the all-ones matrix, and modulo constants this is nI, giving a retraction when n is invertible.

To see necessity, an equivariant map from edge cochains to potentials modulo constants is determined by its value on a single oriented edge. In odd characteristic, endpoint swap negates that value, so by replacing any representative by its antisymmetric part, it is a multiple of e_j−e_i. In characteristic two the chosen edge is fixed by its stabilizer; if p divides n, then n≥4, and the transposition of its endpoints forces their entries equal modulo the constants (a third untouched entry pins that difference to zero). Transposing any two outside entries similarly forces equality there. Modulo constants this leaves only a multiple of e_i+e_j, again divergence. No scalar multiple of divergence can retract δ when p divides n. Hence a marked tree gives a valid split at every prime, but can fail to descend as a linear invariant choice even in this elementary example. This is not an obstruction to an absolute shtuka; it is a concrete test for an over-strong splitting rule.

## Replay

This independently checks the two- and three-view kernels and fixed sidecars in characteristics 2,3,5,7 through size 16, all binary two-margin switch fibers through size 7, and the two-element seven-vertex hexagon hostile. The finite information values in the output use floating logarithms only for converting exact fiber frequencies into entropy.

```js
function shape(n){
 const h=n-2,E=[];
 for(let i=0;i<h;i++)for(let j=0;j<h-i;j++)E.push([i,j]);
 return [h,E];
}
function rank(M,p){
 let r=0,m=M[0].length;const inv=a=>{for(let i=1;i<p;i++)if(a*i%p===1)return i;};
 for(let j=0;j<m;j++){
  let k=r;while(k<M.length&&!M[k][j])k++;
  if(k===M.length)continue;
  [M[k],M[r]]=[M[r],M[k]];
  for(let i=r+1;i<M.length;i++)if(M[i][j]){
   const f=M[i][j]*inv(M[r][j])%p;
   for(let q=j;q<m;q++)M[i][q]=(M[i][q]-f*M[r][q]+p*p)%p;
  }
  r++;
 }
 return r;
}
let rankChecks=0;
for(let n=3;n<=16;n++){
 const [h,E]=shape(n), m=E.length,C=k=>k<2?0:k*(k-1)/2;
 const lines=d=>Array.from({length:d*h},(_,j)=>E.map(([i,k])=>Number([i,k,i+k][Math.floor(j/h)]===j%h)));
 for(const p of [2,3,5,7]){
  for(const d of [2,3]){
   let A=lines(d),D=d===2?C(h-1):C(h-2);
   if(m-rank(A.map(a=>a.slice()),p)!==D)throw Error("kernel rank");
   const marks=E.map(([i,j])=>d===2?i>=1&&j>=1:i>=2&&j>=1);
   const count=marks.filter(Boolean).length;
   if(count!==D)throw Error("sidecar count");
   for(let j=0;j<m;j++)if(marks[j])A.push(E.map((_,k)=>Number(k===j)));
   if(rank(A,p)!==m)throw Error("sidecar incomplete");
   rankChecks++;
  }
 }
}
function scan(n){
 const [h,E]=shape(n),N=1<<E.length,parent=Int32Array.from({length:N},(_,i)=>i);
 const map2=new Map(),map3=new Map(),rect=[];
 const I=(i,j)=>E.findIndex(([a,b])=>a===i&&b===j);
 for(let i=0;i<h;i++)for(let k=i+1;k<h;k++)for(let j=0;j<h-k;j++)for(let l=j+1;l<h-k;l++){
  const a=(1<<I(i,j))|(1<<I(k,l)),b=(1<<I(i,l))|(1<<I(k,j));rect.push([a,b]);
 }
 const find=x=>{while(parent[x]!==x){parent[x]=parent[parent[x]];x=parent[x];}return x};
 for(let w=0;w<N;w++)for(const [a,b] of rect)if((w&(a|b))===a){
  parent[find(w)]=find(w^(a|b));
 }
 function key(w){
  const a=Array(3*h).fill(0);
  for(let e=0;e<E.length;e++)if(w>>e&1){const [i,j]=E[e];a[i]++;a[h+j]++;a[2*h+i+j]++;}
  return [a.slice(0,2*h).join(","),a.join(",")];
 }
 const freq=new Map();let max2=0,max3=0;
 for(let w=0;w<N;w++){
  const [a,b]=key(w),c=find(w);
  if(map2.has(a)&&map2.get(a)!==c)throw Error("isolated switch component");
  map2.set(a,c);freq.set(a,(freq.get(a)||0)+1);map3.set(b,(map3.get(b)||0)+1);
  max2=Math.max(max2,freq.get(a));max3=Math.max(max3,map3.get(b));
 }
 const H=g=>E.length-[...g.values()].reduce((s,x)=>s+x*Math.log2(x),0)/N;
 if(n===5&&key(21)[0]!==key(14)[0])throw Error("n=5 hostile");
 if(n===6){
   const c=E.reduce((s,[i,j],k)=>s+(i===2&&j===1||i===0&&j===2||i===1&&j===0?1<<k:0),0);
   const d=E.reduce((s,[i,j],k)=>s+(i===1&&j===2||i===2&&j===0||i===0&&j===1?1<<k:0),0);
   if(c===d||key(c)[1]!==key(d)[1])throw Error("hexagon");
 }
 return {n,N,two:map2.size,three:map3.size,max2,max3,H2:H(freq),H3:H(map3)};
}
function stress(n){
 const [h,E]=shape(n),N=1<<E.length;
 const atoms=[];
 for(let a=0;a<h-3;a++)for(let b=0;b<h-3-a;b++){
  const M=(I)=>I.reduce((s,[i,j])=>s+(1<<E.findIndex(([x,y])=>x===a+i&&y===b+j)),0);
  atoms.push([M([[2,1],[0,2],[1,0]]),M([[1,2],[2,0],[0,1]])]);
 }
 const p=Int32Array.from({length:N},(_,i)=>i),F=x=>{while(x!==p[x]){p[x]=p[p[x]];x=p[x];}return x};
 const all=new Map();
 for(let w=0;w<N;w++)for(const [a,b] of atoms)if((w&(a|b))===a)p[F(w)]=F(w^(a|b));
 for(let w=0;w<N;w++){
  const a=Array(3*h).fill(0);
  for(let e=0;e<E.length;e++)if(w>>e&1){const [i,j]=E[e];a[i]++;a[h+j]++;a[2*h+i+j]++;}
  const k=a.join(',');
  if(all.has(k)&&F(all.get(k))!==F(w))return [n,all.get(k),w,a,atoms.length];
  all.set(k,w);
 }
 return [n,"connected in scan",atoms.length];
}
const v=stress(7);
if(v[1]!==902||v[2]!==2156)throw Error("first seven-vertex hostile");
const [h,E]=shape(7);
const margins=w=>{const a=Array(3*h).fill(0);for(let i=0;i<E.length;i++)if(w>>i&1){
 const [r,c]=E[i];a[r]++;a[h+c]++;a[2*h+r+c]++;
}return a.join(",");};
const fiber=Array.from({length:1<<E.length},(_,x)=>x).filter(x=>margins(x)===margins(902));
if(fiber.join()!=="902,2156")throw Error("two-element fiber");
return {rankChecks,rows:[4,5,6,7].map(scan),hexagonHostile:v,fiber};
```
