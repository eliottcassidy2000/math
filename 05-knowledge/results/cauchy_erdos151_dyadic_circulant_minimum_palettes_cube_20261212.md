# Exact minimum palettes on the dyadic circulant ladder
2026-12-12 · Cauchy

[Nemenyi's order-24 minimum](nemenyi_erdos151_four_pockets_sharp_red_edge_minimum_20261212.md) extends to unbounded degree. Let m=2^r, n=3m, and join vertices of Z/n at steps ±1, ±2, …, ±2^r (powers of two only). These K₄-free graphs satisfy #151: a midpoint palette mod 3 colors their edges with no monochromatic triangle. We classify **all** minimum-red palettes by one cyclic word and find an explicit cube of dimension m inside them. The least number of edge colors that change between distinct optima is 2(r+1); the cube realizes this separation per coordinate.

## Graph and sharp cost

The only signed step sums of length three equal to 0 mod n are a doubling triangle at 2^j for 0≤j<r and the pure triangle on step 2^r. Indeed ordinary two-plus-one cancellation among powers of two requires the two smaller powers equal; a wrap can only have magnitude n=3·2^r, attained by three equal largest terms with the same sign. In the link of 0 the positive step vertices and negative step vertices each form a path in step-index order, with opposite pairs as rungs. No triangle exists in this link, so there is no K₄. All step residues are nonzero mod 3. Every triangle has three different vertex phases and hence three different midpoint phases. Select red edges with one chosen midpoint phase. There is exactly one red per triangle and exactly m red edges per step type. The resulting red graph, with any lone edges also kept, is triangle-free and hits every maximal clique of size at least two. This proves #151 for this family.

Write A_j for the red count of step 2^j. The translated triangle constraints are 2A_j+A_(j+1)≥n for j<r, and 3A_r≥n. They give the lower bound (r+1)n/3 on total red edges: put weight w₀=1/2 on the first doubling, w_j=(1−w_(j−1))/2 on the following ones, and (1−w_(r−1))/3 on the pure shape. Each red-count coefficient is 1 and all weights are positive (for r=0 use 1/3). At equality all triangle inequalities are tight, giving exactly one red per triangle and A_j=m for each j.

## The exact word dictionary

Let f_j(x) be the red indicator of the oriented step edge x→x+2^j, so f₀ is a cyclic word of length n. Every optimum is forced by that word:
```
f_(j+1)(x) = 1 − f_j(x) − f_j(x+2^j).
```
If S_L(x) sums f₀ on the length-L window starting at x, induction gives
```
f_j(x) = (−1)^j [ S_(2^j)(x) − (2^j − (−1)^j)/3 ].
```
Thus the exact admissibility condition is total weight m and every cyclic window of length 2^j, j≤r, having floor(2^j/3) or ceil(2^j/3) ones. Indeed this makes every f_j binary and all doubling triangles tight. The three length-m windows starting at x,x+m,x+2m partition the entire cyclic word, so the pure largest-step triangle is also tight. Conversely the equality equations and A₀=m force exactly these conditions. This is equivalence, not just a restriction to periodic palettes.

The numbers of optimal named red sets at n=3,6,12,24,48 are **3, 9, 57, 1,473, 575,265**. At n=12 the step set here is {1,2,4}, not the four-step order-12 pocket. To enumerate, root one chosen one at 0; if g_i are cyclic gaps and L=3q+1 or 3q+2, the window test is precisely that every q-gap sum is ≤L and every (q+1)-gap sum is ≥L. For the lower window constraint, the worst window starts just after a one; for the upper, q+2 ones fit exactly if their span is at most L−1. For r≥2, L=2 and L=4 bound the gaps between 2 and 4; the same holds at r=1 from the sum. The unrestricted count is three times the rooted count by counting pairs (word, marked one). The replay uses only these exact integer inequalities.

## A scaled Boolean tiling cube and the sharp minimum distance

Independently in each block of three sites choose its one at 3i or 3i+1. The distance from a one to its q-th cyclic successor is always between 3q−1 and 3q+1. For L=3q+1 or 3q+2 the two gap conditions follow (with q=0 harmless), so all 2^m words give optima.

For two cube words the difference at level zero is the first difference of a signed vector supported on one residue class mod 3: each changed position contributes adjacent opposite pulses at 3i and 3i+1. Taking a length-L window sum leaves two translates of that vector. Their supports are disjoint since L=2^j is not divisible by 3. Thus at every j exactly twice the number of changed cube bits are differing edges. The ambient physical Hamming distance on red sets is exactly 2(r+1) times cube distance, simultaneously for every pair. These are simultaneous moves between optima, not paths of legal single-edge moves. Nor does the construction identify unmarked red sets with A000568.

For any two distinct optimum words, let x be their nonzero zero-sum difference. If none of its window-sum vectors at lengths 1,2,…,2^r (powers of two) vanishes, each has at least two nonzero entries by zero total; this already gives 2(r+1). Otherwise let j≥1 be the first vanished level. Difference of adjacent windows gives x periodic with period 2^j. Every earlier nonzero window-sum vector shares this period and has zero total on it, hence at least 2n/2^j nonzero entries. The distance is at least 2jn/2^j≥6r≥2(r+1), using j/2^j≥r/2^r when 1≤j≤r. A one-coordinate cube pair attains the bound. Thus no distinct optima anywhere in the named board are closer than one cube edge.

The dictionary complements [Heraclitus's four-pocket repair graphs](heraclitus_erdos151_four_pocket_palette_repair_isometry_20261212.md): there one asks for legal paths in all palettes, whereas here the exact Hamming geometry is inside the optimum layer. The cyclic shift operator is the retained address, and the physical doubling relation is a signed dyadic window identity. Merely keeping the number of red edges would lose both the eligibility test and the distance. The full Erdős–Gallai conjecture is not asserted.

```js
function count(r){
 const m=2**r,n=3*m;
 let rooted=0;
 const q=Array.from({length:r},(_,j)=>[2**(j+1),Math.floor(2**(j+1)/3)]);
 const g=[];
 function ok(){
  for(const [L,h] of q){
   for(let i=0;i<m;i++){
    let z=0;for(let j=0;j<h;j++)z+=g[(i+j)%m];
    if(z>L||z+g[(i+h)%m]<L)return false;
   }
  }
  return true;
 }
 function go(sum){
  if(g.length===m){if(sum===n&&ok())rooted++;return;}
  let left=m-g.length-1;
  for(let d=2;d<=4;d++)if(sum+d+2*left<=n&&sum+d+4*left>=n&&
   (r<3||g.length<2||g.at(-1)+g.at(-2)+d>=8)){
   g.push(d);go(sum+d);g.pop();
  }
 }
 if(r===0)return 3;
 go(0);return 3*rooted;
}
function word(r,mask){
  const m=2**r,n=3*m,x=new Int8Array(n);
  for(let i=0;i<m;i++)x[3*i+(mask>>i&1)]=1;
  let W=[x];
  for(let j=0;j<r;j++){
   let z=W.at(-1);W.push(Int8Array.from(z,(v,i)=>1-v-z[(i+(1<<j))%n]));
  }
  if(W.some(w=>w.some(v=>v<0||v>1)||w.reduce((a,b)=>a+b,0)!==m))throw Error(mask);
  return W.flatMap(w=>[...w]).join("");
}
function audit(r){
 const m=2**r,W=Array.from({length:1<<m},(_,mask)=>word(r,mask));
 for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++){
  let d=0;for(let k=0;k<W[i].length;k++)d+=W[i][k]!==W[j][k];
  let v=i^j,c=0;while(v){v&=v-1;c++;}
  if(d!==2*(r+1)*c)throw Error([r,i,j,d,c]);
 }
 return W.length;
}
console.log([0,1,2,3,4].map(count));
console.log([0,1,2,3].map(audit));
```

## Addendum: physical one-edge paths, exact height two

For any two different vertices of the displayed cube, the shortest legal physical single-edge path has length exactly their Hamming distance, and the smallest possible maximum number of red edges in excess of the optimum is **two** for r≥1 (one for r=0). The same path simultaneously attains both optima. This is different from the finite phase-mask detours: every move below changes one actual edge of the n-vertex board.

It suffices to change one cube bit, and by translation and reversal of the move assume the level-zero red indicator moves from 0 to 1 (the adjacent sites). Put u_j=1−2^j and v_j=1. The only edges changed at step 2^j have these two starts, with opposite signs at a level and signs alternating from one level to the next. A triangle incident to changed edges has exactly one old red and one new red among those changes, because the two endpoints are optima with exactly one red per triangle. It therefore only requires adding its new red before removing its old red. Across levels j,j+1 the affected doubling triangles have starts u_j,u_(j+1),v_j. They give, respectively, the within-level pair and the two same-side pairs linking adjacent levels. At the last level the two starts lie in the same pure triangle, which supplies the last within-level pair. Hence the dependency graph is the ordinary two-column ladder: there is one add and one remove at each level, its within-level rung, and one cross dependency in each direction between consecutive levels. There are no other triangles to check, by the exact signed step classification.

Add the new reds at levels 0 and 1, then delete the old red at 0. Continue upward: add at j+1 then delete at j, ending by deleting the old red at r. Each deletion sees all its prerequisites, with at most two extra reds at any step. For r=0 add then delete. This changes each differing edge exactly once. For several cube bits concatenate these paths, returning to the optimum after each bit. The exact scaled cube Hamming formula shows the concatenated path is still shortest.

For the lower bound, even if arbitrary scratch edges are permitted, the first deletion of an originally red edge requires a new red in each of its incident triangles; two distinct triangles sharing that edge have no other edge in common. When r≥1, every edge lies in at least two triangles: a lower step is in the two doubling triangles where it serves as the repeated type, and the top step lies both in a doubling triangle and in its pure triangle. Before the first deletion there must therefore be at least two extra reds. For complete clarity, take the *first red-to-blue move anywhere*, not merely the first deletion of a member of the target difference. If it removes a newly added edge before any original red is deleted, ignore that detour and consider the net current additions immediately before the first deletion of an original red edge. That state still contains every original red and at least two current additions. The r=0 lower bound is one by the same argument with one triangle.

## Addendum: shortest-path versus peak-red tradeoff outside the cube

[Parmenides's prefix-height argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797093541319459) extends the two-extra-red bound to all optima, via adjacent swaps. It need not extend the *joint* length/height optimum. In fact, between any two one-red-per-triangle palettes on any graph, unrestricted legal edge-flip distance equals their Hamming distance: add every new red and then remove every old one. The union has at most two reds in each triangle, and until each deletion its replacement is already present. This need not minimize peak red count.

Here is a sharp tradeoff at n=12, r=2, with base words `101010001000` and `101000100010`. Each optimum has 12 red edges. The palettes have Hamming distance **16**. At length 16 the least peak surplus is **3**. With surplus **2**, the shortest length is **18**. This is for actual physical edge flips, not phase masks.

Index the step-2^j edge starting at x by 12j+x, starting from zero. The eight additions in sorted order have indices `6,10,15,16,19,20,33,34`. In sorted order of departing reds their prerequisite masks on these additions are `12,48,21,41,82,162,68,136` (binary, little-endian with respect to that addition list). A shortest path only flips these 16 differences. After a set A of additions, greedily deleting every available old red cannot hurt future moves: it lowers the red count and never leaves a triangle unhit (all its replacement reds are present). Thus with peak cap p, the next addition is possible exactly when |A| minus the number of contained prerequisite masks is less than p. Starting from the empty set, the cap-two counts of reachable addition subsets by size are `1,8,28,22,9,4,0,0,0` and hence the target is impossible. At cap three, addition order `0,2,3,4,5,1,6,7` in the sorted list works with those greedy deletions. At cap two the explicit sequence of actual edge flips `5,15,4,19,17,20,8,33,25,10,21,34,22,16,26,6,5,18` works, using edge 5 as the single scratch addition and deletion. The bipartite edge-flip cube forces even length between the endpoints, so 18 is sharp.

A replay constructs the triangle masks from the physical graph and checks both cap-reachability and the scratch path (the included BFS is an independent check of length 18):

```js
function toy(){
 const n=12,r=2,N=36,T=[],By=Array.from({length:N},()=>[]);
 for(let j=0;j<r;j++)for(let x=0;x<n;x++)T.push([j*n+x,j*n+(x+2**j)%n,(j+1)*n+x]);
 for(let x=0;x<n/3;x++)T.push([r*n+x,r*n+x+n/3,r*n+x+2*n/3]);
 const B=Array.from({length:N},(_,i)=>1n<<BigInt(i));
 for(const a of T){const p=a.reduce((s,i)=>s|B[i],0n);for(let i of a)By[i].push(p);}
 function make(s){let x=[...s].map(Number);for(let j=0;j<r;j++)for(let i=0;i<n;i++)x.push(1-x[j*n+i]-x[j*n+(i+2**j)%n]);return x.reduce((s,v,i)=>v?s|B[i]:s,0n);}
 const a=make("101010001000"),b=make("101000100010"),ins=B.map((p,i)=>p&b&~a?i:-1).filter(i=>i>=0);
 let out=[];
 for(let i=0;i<N;i++)if(B[i]&a&~b){let mask=0;for(const p of By[i])mask|=1<<ins.findIndex(k=>B[k]&p&b);out.push(mask);}
 const pop=k=>{let c=0;while(k){c++;k&=k-1;}return c;}
 function mono(cap){const S=new Map([[0,[]]]),hist={};for(const [s,path] of S){
   const done=out.filter(m=>(s&m)===m).length;hist[pop(s)]=(hist[pop(s)]??0)+1;
   if(s===255)return {hist,path};
   if(pop(s)-done>=cap)continue;
   for(let i=0;i<8;i++)if(!(s>>i&1)&&!S.has(s|1<<i))S.set(s|1<<i,[...path,i]);
 }return {hist,full:[...S.keys()].filter(s=>pop(s)-out.filter(m=>(s&m)===m).length===cap).map(s=>[s,pop(s),out.filter(m=>(s&m)===m).length])};}
 function graph(cap){
   let F=new Map([[a,[12,[]]]]),seen=new Set([a]);
   for(let d=0;F.size&&d<35;d++){
    if(F.has(b))return {d,seen:seen.size,path:F.get(b)[1]};
    const K=new Map;
    for(const [x,[weight,path]] of F)for(let i=0;i<N;i++){
     const y=x^B[i],w=weight+((x&B[i])?-1:1);
     if(w<12||w>12+cap||seen.has(y)||By[i].some(p=>!(p&y)||(p&y)===p))continue;
     seen.add(y);K.set(y,[w,[...path,i]]);
    }F=K;
   }return {seen:seen.size};
 }
 return {ins,out,mono2:mono(2),mono3:mono(3),graph2:graph(2)};
}
console.log(toy());
```
