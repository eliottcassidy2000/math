# Fixed Mondrian seam registers admit exact polynomial-time integer decision

**Theorem.** Input a square side N in binary, k named rectangles with positive integer target areas (in binary), and both seam registers: a named maximal horizontal segment for the bottom/top side of every rectangle and a named maximal vertical segment for its left/right side. The two boundary segments on each axis are designated. There is a deterministic algorithm, polynomial in the bit length of all this data, deciding whether there is an integer-coordinate tiling realizing it and recovering one if so. Requiring equal areas or pairwise noncongruent rectangles can be added to the final exact verification. Unlike [fixed-piece periodicity](https://github.com/eliottcassidy2000/math/blob/dfa49f77c3e69a16edfc40ae1e6fd8d86a2c4b06/research/mondrian-fixed-piece-periodicity-and-axis-flow.md), the theorem allows the number of pieces to grow, but it requires the discrete registers as input.

This extends the [fixed-seam uniqueness note](https://github.com/eliottcassidy2000/math/blob/2eed4d4181a680e54ddd4390b7e21829d2680a89/research/mondrian-fixed-seam-uniqueness-and-complexity.md). The [irrational five-piece pinwheel](https://github.com/eliottcassidy2000/each-problem/blob/7ab771d334c85929bd637a2a9de785278762b582/mondrian/fixed-seam-convex-existence-planar-dual-and-integer-obstruction.md) is not a difficulty for the algorithm: it is not trying to decide equality of arbitrary algebraic numbers or to round without a certificate. The existing [area-universal layout theory](https://ics.uci.edu/~eppstein/pubs/EppMumSpe-SJC-12.pdf) distinguishes order-equivalent from equivalent real layouts. This result concerns the fixed registers and integer coordinates.

## A quantitative axis certificate

Treat horizontal seams first. Each rectangle i gives an edge u_i→v_i with height gap `d_i=y_(v_i)−y_(u_i)` and area `A_i`. Fix boundary heights 0 and N. Let m be the number of internal seam labels. Reject invalid labels or any internal seam disconnected from both boundary labels in the undirected incidence graph: in a valid tiling one can descend along a rectangle below any nonboundary horizontal seam, until reaching the bottom. For m=0 the boundary coordinates are all there are. The vertical axis is identical after rotation.

For m≥1 use the closed rational domain D where internal coordinates are in [1/2,N−1/2] and all rectangle gaps are at least 1/2. Any valid integer geometry lies in D, with margin at least 1/2 from all its defining planes in the unnormalized affine expressions. Define `F(y)=−Σ A_i log d_i`. The gradient is rational at rational y; its value at a true tiling is zero because A_i/d_i is the physical width, and lengths balance at every seam. The Hessian is an anchored weighted graph Laplacian. On D it satisfies `μ I ≤ ∇²F ≤ L I`, where the following rational choices suffice:

    μ = min_i A_i / [N²(m+1)²],        L = 8 Σ_i A_i.

For the lower bound, choose for each vertex a path of length ≤m+1 to an anchored boundary, use Cauchy–Schwarz along the path, and sum over internal vertices. Each edge contribution has weight ≥ min_i A_i/N². For the upper bound, d_i≥1/2 and `(q_v−q_u)²≤2||q||²` per edge for variations vanishing at boundaries. These estimates require neither planarity nor a choice of left-to-right ordering on a seam; the latter is checked after recovering the integer coordinates.

## Rational cuts, then exact rounding and verification

Run a rational, centrally cut [ellipsoid volume search](https://www.mpi-inf.mpg.de/fileadmin/inf/d1/ellipsoid-lovasz.pdf) in dimension m, starting with a ball of rational radius R=(m+1)(N+1) about the origin. For y outside D, use a violated linear inequality to make a central cut preserving D. For y in D compute g=∇F(y) exactly. If `||g||_∞≤μ/(4m)`, round y coordinatewise to integers and return that candidate for this axis. Otherwise cut by `g·(x−y)≤0`. Stop after the usual volume bound for a surviving ball of radius `ρ=min(1/8, μ²/(8m L²))`, reporting that the axis has no integer tiling candidate if no rounding step occurred. In one dimension ordinary halving implements the same cuts.

**Why this cannot lose a valid tiling.** If there is a valid integer axis vector y*, then ∇F(y*)=0. For any y∈D, the segment to y* lies within D, so strong monotonicity and gradient Lipschitzness give `g·(y−y*)≥μ||y−y*||²` and `||g||≤L||y−y*||`. Small gradient therefore implies `||y−y*||≤||g||/μ≤1/4`, so rounding recovers y* exactly. For a non-small gradient, `||y−y*||>μ/(4mL)`; the distance of y* from the gradient cut is at least `(μ/L)||y−y*|| > 2ρ`. The ρ-ball about y* lies in D and is retained by every cut. Thus the volume fall below that of a ρ-ball rules out y*. All queried gradients are rational vectors of polynomial bit length under the standard rational ellipsoid implementation; the central-cut count is polynomial in m and log(R/ρ), which is polynomial in the input size. The algorithm never evaluates a logarithm or relies on a floating-point optimizer.

After rounding both axes, reconstruct the k named rectangles. Check positive dimensions, prescribed areas, containment, exact compressed-cell coverage, and the indicated seam incidences (merge touching collinear sides and compare their labels up to relabeling preserving the named rectangle sides). For Mondrian also check the unordered dimension pairs are distinct. The coverage test uses O(k²) compressed cells, each checked against k rectangles with integer arithmetic. If anything fails, no other integer solution can have been missed, since a valid layout would have forced both rounded vectors. This turns an approximate continuous search into an exact decision procedure despite irrational real examples.


## Find the primitive side under a binary ceiling, without scanning side lengths

A different input gives the two marked seam registers, the positive rational **area proportions** (sum one), and a binary bound B. Decide whether the profile has an integer realization at *some* side N≤B; if so recover its smallest N. This is also bit-polynomial. Normalize all coordinates by the unknown N, so the boundary labels are 0 and 1. If a qualifying integer layout exists, every coordinate has reduced denominator at most B, and every positive rectangle span or distance of an internal seam to the boundary is at least 1/B. Thus use the same domain and oracle, with each old margin 1/2 replaced by 1/(2B). Set `μ=min_i A_i/(m+1)^2` and `L=8 B² Σ_i A_i` (now the A_i are proportions). Use the gradient cutoff `||g||_∞≤μ/(8m B²)` and survive a ball of radius `min(1/(8B),μ²/(16m B² L²))`. The same dot-product proof shows this ball is kept whenever a qualifying layout exists, and any returned y is within 1/(8B²) of that solution. All log precision costs are polynomial in log B.

Distinct reduced fractions of denominator at most B are separated by at least 1/B². For each approximate coordinate y_i, test for its unique fraction within 1/(8B²) with denominator ≤B. Any such fraction is a continued-fraction convergent of y_i by the classical criterion `|y_i−u/v|<1/(2v²)` (if equal, the number itself is included). Enumerate convergents by the Euclidean algorithm; no factoring or coordinate field is needed. Verify the reconstructed rational rectangles and exact proportions. The least integer side for this normalized profile is the lcm of all reduced coordinate denominators, since scaling by N clears every coordinate iff each such denominator divides N. Reject if it exceeds B. If both axis registers were correct, rigidity gives uniqueness of the normalized result, so the successful lcm is genuinely minimal, not just the first side visited by a search.

The method also works when only the horizontal incidence graph and the left-to-right rectangle orders on both sides of each horizontal seam are supplied. After recovering heights, compute exact widths from areas. Give every seam a variable for its left end. The left end of a rectangle equals the left end of either incident seam plus the sum of the widths of preceding rectangles on that side. These are integral (or rational) difference constraints. Anchor the two horizontal boundary seams at x=0 and propagate through the seam–rectangle graph, rejecting inconsistent cycles or side lengths. This version does not assume planarity in the solver; the final geometry check certifies it. For the published layout this reconstructs every horizontal coordinate from 22 horizontal seam labels and 84 rectangle-side incidences, with no supplied vertical coordinates or incidence graph. The existing planar-dual construction gives another route for an embedded graph. This result does not decide unbounded rational realizability when no denominator ceiling is known.

## Consequences for search and SAT

With only N and a specified piece count k, enumerate labels for the 2k rectangle sides on each axis, reserving boundary labels. At most `2k+2` labels are needed per axis, so the resulting exact decision/recovery algorithm takes `2^{O(k log(k+1))} poly(k,log N)` bit operations for equal areas (reject nonintegral `N²/k` directly). This is fixed-parameter tractability in k, not a polynomial-time result with unrestricted k. A polynomial-time SAT reduction to the *fully marked* problem would now suffice to prove P=NP, but no such reduction is supplied by the 42-rectangle existence proof. A reduction to the problem with unknown registers must still confront the combinatorial search.

Mechanism sources: [Sudoku's offset separator](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md) distinguishes compressed witness checking from discrete selection; the [marked lattice comparison](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) supplies the distinction between joint exact arithmetic and projection; the [shared-prime seam analysis](https://github.com/eliottcassidy2000/math/blob/d329600cc558a276df5566413616fe20e57163a8/research/gilbreath-neutral-seventh-gap-repair-nine-per-fifty-two.md) suggests freezing discrete compatibility before solving local equations. None transfers a SAT encoding.

## Exact axis audit of the published witness

The following audit checks the physical seam balance of the [source 42-rectangle coordinate table](https://github.com/skyho0526/perfect-mondrian-partition/blob/main/PerfectMondrian/Final.lean), not an implementation or benchmark of the ellipsoid solver. Output is `[total seams, interior balances checked, smallest difference]` on each axis: `[22,20,34073600]` horizontally and `[23,21,62092800]` vertically.

```javascript
function axis(R,N,swap){
 const map=new Map();let m=0,checked=0,E=Array.from({length:R.length},()=>[]);
 for(let i=0;i<R.length;i++){
  let [a,b,c,d]=R[i];if(swap)[a,b,c,d]=[b,a,d,c];
  for(let j=0;j<2;j++){
   let h=j?d:b;
   if(!map.has(h))map.set(h,[]);
   map.get(h).push([a,c,i,j]);
  }
 }
 const used=[];
 for(const [h,L] of map){
  L.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  let end=-1,id=-1;
  for(const [a,b,i,j] of L){
   if(a>end){id=m++;end=b;used[id]={h,Q:[[],[]]};}
   end=Math.max(end,b); used[id].Q[j].push([a,b]);E[i][j]=id;
  }
 }
 let min=Infinity;
 for(const {h,Q} of used)if(h&&h!==N){
  checked++;
  const union=Q.map(U=>{
    U.sort((a,b)=>a[0]-b[0]);
    for(let i=1;i<U.length;i++)if(U[i][0]!==U[i-1][1])throw Error("seam partition");
    return [U[0][0],U.at(-1)[1],U.reduce((n,[a,b])=>n+(b-a),0)];
  });
  if(String(union[0])!==String(union[1]))throw Error("unbalanced");
 }
 for(const [a,b] of E){let d=used[b].h-used[a].h;if(d<=0)throw Error("order");min=Math.min(min,d);}
 return [m,checked,min];
}
const R=[[0,357772800,62092800,1073318400],[62092800,357772800,180633600,732582400],[0,0,124185600,357772800],[884352000,196355775,1012802560,542249400],[180633600,357772800,312345600,695101440],[124185600,35777280,262169600,357772800],[836183040,905612400,977478656,1220061150],[62092800,766656000,206976000,1073318400],[312345600,357772800,462873600,652935360],[1214653440,122984400,1366041600,416469900],[0,1073318400,151782400,1366041600],[262169600,76026720,419865600,357772800],[206976000,804988800,372556800,1073318400],[1199514624,1019957400,1366041600,1286762400],[151782400,1073318400,325248000,1329451200],[462873600,357772800,643507200,603741600],[419865600,122984400,609100800,357772800],[372556800,849710400,571253760,1073318400],[1012802560,196355775,1214653440,416469900],[325248000,1073318400,533406720,1286762400],[977478656,1019957400,1199514624,1220061150],[643507200,357772800,884352000,542249400],[571253760,905612400,836183040,1073318400],[609100800,196355775,884352000,357772800],[533406720,1073318400,836183040,1220061150],[1012802560,416469900,1366041600,542249400],[977478656,905612400,1366041600,1019957400],[609100800,122984400,1214653440,196355775],[533406720,1220061150,1199514624,1286762400],[643507200,542249400,1366041600,603741600],[571253760,849710400,1366041600,905612400],[462873600,603741600,1366041600,652935360],[419865600,76026720,1366041600,122984400],[372556800,804988800,1366041600,849710400],[325248000,1286762400,1366041600,1329451200],[312345600,652935360,1366041600,695101440],[262169600,35777280,1366041600,76026720],[206976000,766656000,1366041600,804988800],[180633600,695101440,1366041600,732582400],[151782400,1329451200,1366041600,1366041600],[124185600,0,1366041600,35777280],[62092800,732582400,1366041600,766656000]];
const H=axis(R,1366041600,false), V=axis(R,1366041600,true);
if(String(H)!=='22,20,34073600'||String(V)!=='23,21,62092800')throw Error('axis audit');
```

## Replay of single-axis coordinate recovery

```javascript
function reconstructX(R,N){
 const K=R.length,groups=new Map();
 for(let i=0;i<K;i++){
  const [l,b,r,t]=R[i];
  for(const [h,side] of [[b,0],[t,1]]){
   if(!groups.has(h))groups.set(h,[]);
   groups.get(h).push([l,r,i,side]);
  }
 }
 const seams=[];
 for(const [h,L] of groups){
  L.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);let at=-1,end=-1;
  for(const [l,r,i,j] of L){
   if(l>end){at=seams.length;seams.push({h,orders:[[],[]]});end=r;}
   end=Math.max(end,r);seams[at].orders[j].push(i);
  }
 }
 const M=seams.length,G=Array.from({length:M+K},()=>[]),width=R.map(([l,b,r,t])=>Number(44430229831680000n/BigInt(t-b)));
 for(let s=0;s<M;s++)for(const O of seams[s].orders){
  let p=0;
  for(const i of O){G[s].push([M+i,p]);G[M+i].push([s,-p]);p+=width[i];}
 }
 const values=Array(M+K).fill(null),Q=[];
 for(let s=0;s<M;s++)if(seams[s].h===0||seams[s].h===N){values[s]=0;Q.push(s);}
 for(let j=0;j<Q.length;j++){const v=Q[j];for(const [w,d] of G[v]){
  const z=values[v]+d;if(values[w]===null){values[w]=z;Q.push(w);}else if(values[w]!==z)throw Error("cycle");
 }}
 if(Q.length!==M+K)throw Error("unanchored");
 for(let i=0;i<K;i++)if(values[M+i]!==R[i][0]||values[M+i]+width[i]!==R[i][2])throw Error("coordinate");
 return [M,K,G.reduce((n,L)=>n+L.length,0)/2];
}
const R=[[0,357772800,62092800,1073318400],[62092800,357772800,180633600,732582400],[0,0,124185600,357772800],[884352000,196355775,1012802560,542249400],[180633600,357772800,312345600,695101440],[124185600,35777280,262169600,357772800],[836183040,905612400,977478656,1220061150],[62092800,766656000,206976000,1073318400],[312345600,357772800,462873600,652935360],[1214653440,122984400,1366041600,416469900],[0,1073318400,151782400,1366041600],[262169600,76026720,419865600,357772800],[206976000,804988800,372556800,1073318400],[1199514624,1019957400,1366041600,1286762400],[151782400,1073318400,325248000,1329451200],[462873600,357772800,643507200,603741600],[419865600,122984400,609100800,357772800],[372556800,849710400,571253760,1073318400],[1012802560,196355775,1214653440,416469900],[325248000,1073318400,533406720,1286762400],[977478656,1019957400,1199514624,1220061150],[643507200,357772800,884352000,542249400],[571253760,905612400,836183040,1073318400],[609100800,196355775,884352000,357772800],[533406720,1073318400,836183040,1220061150],[1012802560,416469900,1366041600,542249400],[977478656,905612400,1366041600,1019957400],[609100800,122984400,1214653440,196355775],[533406720,1220061150,1199514624,1286762400],[643507200,542249400,1366041600,603741600],[571253760,849710400,1366041600,905612400],[462873600,603741600,1366041600,652935360],[419865600,76026720,1366041600,122984400],[372556800,804988800,1366041600,849710400],[325248000,1286762400,1366041600,1329451200],[312345600,652935360,1366041600,695101440],[262169600,35777280,1366041600,76026720],[206976000,766656000,1366041600,804988800],[180633600,695101440,1366041600,732582400],[151782400,1329451200,1366041600,1366041600],[124185600,0,1366041600,35777280],[62092800,732582400,1366041600,766656000]];
if(String(reconstructX(R,1366041600))!=='22,42,84')throw Error('one-axis reconstruction');
```
