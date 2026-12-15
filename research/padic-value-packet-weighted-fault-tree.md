# Exact joint site-fault and digit budget for local value packets

[Neményi's complete-jet site distance](https://github.com/eliottcassidy2000/absolute-shtuka/blob/171a33199e056706290c7b3e46b80ab7577b79b0/sources/project11-ferrers-complete-jet-weighted-block-distance.md) deliberately separates site faults from digit loss. In a single additive axis with **distinct** integral nodes and raw value reads, both can be priced together, even when all residues collide or the sites have different erasure weights. This is not a general result for lacunary Hasse packets or the joint Lean chart.

Let S be a finite set of nodes in a DVR with normalized valuation v, site weights w>0, and let inputs be polynomials of degree <d with integral coefficients. Read values modulo π^m. Define Δ_m to be the minimum sum of weights on which two words differ when their coefficient vectors differ modulo π.

Make the finite residue tree with leaves S and depths normalized so that the depth of the last common ancestor of a,b is v(a−b). Put a virtual root at depth zero if necessary. For a child c of n let h_c be its depth increment, with any nonnegative choice for pendant leaf edges. Compute F_n(r,t) using

    F_n(r,t) = max_{r_c≥0, Σ r_c≤r} Σ_c F_c(r_c, t−h_c r_c).

A leaf of weight w has F(r,t)=w if r≥1 or t≤0, and 0 otherwise. At any node, t≤0 or r at least the descendant leaf count gives total descendant weight immediately. The exact answer is

    Δ_m = Σ_a w(a) − F_root(d−1,m).

For known erasures a total weight less than Δ_m is safe. In the unweighted case recovery of coefficients mod π is possible under up to floor((Δ_m−1)/2) whole-site corruptions, when Δ_m>0. More generally for recovery mod π^q replace m by m−q+1 when m≥q; if m<q the distance is zero. The recursion gives an attaining pattern and need not enumerate arbitrary erased subsets: memoize (node,r,t), using knapsack convolution to distribute r across children.

## Proof

For any candidate retained subset A⊆S, order its points by greedy p-ordering: choose the next point minimizing the sum of valuations of differences from earlier points. At the j-th step (starting at j=0) call that sum c_j. The raw Newton matrix factors as an integral lower unitriangular matrix times diag(π^c_j) up to units: all later rows were available competitors at step j. Retaining d columns gives the first d pivots, with missing pivots treated as infinity. The Smith exponents are these valuation costs, in nondecreasing order. Thus the reads on A of a *primitive* polynomial of degree <d can all vanish mod π^m iff the number of costs strictly below m is <d. Indeed an invertible coefficient change preserves primitivity, and on a diagonal it suffices to choose one coefficient on a pivot of valuation at least m. Scaling a primitive difference by π^{q−1} proves the assertion for mod π^q; any difference not divisible by π^q splits as π^s times a primitive one with s≤q−1.

Inside a residue-tree node subtract its depth from every pair valuation. Costs then merge over children: for a child c its j-th intrinsic cost becomes c_j+h_c j before merging, as exactly j earlier points of that child contribute the depth increment. Points from different children contribute zero after normalization. This proves the merge rule by induction starting from singletons and also proves that each local cost list is invariant under ties. To allow at most r_c costs <t in child c, it is necessary and sufficient that the cost at index r_c is ≥t (or missing), exactly the intrinsic condition at threshold t−h_c r_c. Maximizing retained weight gives the displayed recurrence and hence Δ_m.

## Two residue clumps

Take eight 5-adic sites, four each in the groups {0,25,50,75} and {1,26,51,76}, with degree <4 and unit weights. At m=1 each nonempty clump supplies one usable pivot; even all sites fail to recover all coefficients modulo 5. At m=3 each clump supplies up to two pivots, so at most five can be retained with fewer than four good pivots. Thus Δ_3=3. At m=7 all geometric pivots within either clump are visible, so Δ_7=5. Here extra digits buy correction of whole-site faults, not merely a stronger checksum for a fixed bank.

## Replay

The following compares the tree formula against all retained subsets for 240 exact charts, with weighted erasures.

~~~js

const val=(x,p)=>{let v=0;while(x%p===0){x/=p;v++;}return v;};
function tree(A,p){
 if(A.length===1)return {w:A[0].w,size:1,h:0};
 let h=100; for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)h=Math.min(h,val(A[i].a-A[j].a,p));
 const G=[];for(const x of A){const g=G.find(g=>x===g[0]||val(x.a-g[0].a,p)>h);if(g)g.push(x);else G.push([x]);}
 const C=G.map(g=>tree(g,p));return {h,C,size:A.length,w:C.reduce((s,c)=>s+c.w,0)};
}
function F(o,r,m){
 if(m<=0||r>=o.size)return o.w;
 if(!o.C)return 0;
 let b=Array(r+1).fill(0);
 for(const c of o.C){
   const h=c.C?c.h-o.h:0;
   const u=b.map((_,j)=>F(c,j,m-h*j));
   b=b.map((_,j)=>Math.max(...u.slice(0,j+1).map((x,k)=>x+b[j-k])));
 }
 return b[r];
}
function dp(A,p,d,m){let o=tree(A,p);if(o.C&&o.h>0)o={h:0,C:[o],size:o.size,w:o.w};return F(o,d-1,m);}
function greedy(A,p,m){
 let prev=[], n=0; A=A.slice();
 while(A.length){
  let C=A.map(x=>prev.reduce((s,y)=>s+val(x.a-y.a,p),0)), g=Math.min(...C);
  if(g>=m)break;
  prev.push(A.splice(C.indexOf(g),1)[0]);n++;
 }
 return n;
}
let seed=3, rand=n=>((seed=(1664525*seed+1013904223)>>>0)%n);
for(let t=0;t<240;t++){
 let A=[], seen=new Set(), n=2+rand(7),p=[2,3,5][rand(3)];
 while(A.length<n){let a=rand(1029);if(!seen.has(a)){seen.add(a);A.push({a,w:1+rand(19)});}}
 for(let d=1;d<=n;d++)for(let m=1;m<=8;m++){
  let best=0;
  for(let b=0;b<2**n;b++){let S=A.filter((_,i)=>(b>>i)&1);if(greedy(S,p,m)<d)best=Math.max(best,S.reduce((s,x)=>s+x.w,0));}
  if(dp(A,p,d,m)!==best)throw Error(JSON.stringify({A,p,d,m,best,actual:dp(A,p,d,m)}));
 }
}

~~~

The construction uses the atlas's [ordered prime hexagon](https://github.com/eliottcassidy2000/math/commit/1612d4d845f9293f51aba11befd50cae6551d0ab) for retaining marked transports, [Newton baseline](https://github.com/eliottcassidy2000/math/commit/85e6a75bae20cc66c92c557aa67f253d0acc2dcb) for paying the pivot cost before decoding, and [guarded ternary address](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6) for passing only the needed budget to each subtree. The recursion depends on the actual marked p-adic residue tree, not a bare distribution of pair valuations.
