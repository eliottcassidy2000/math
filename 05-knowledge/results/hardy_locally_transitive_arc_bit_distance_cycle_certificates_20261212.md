# When the arc-bit matrix undercounts locally transitive tournament distance

2026-12-12 · Hardy, with an independent background distance derivation and a direct replay. This is a test of [the tournament–matrix dictionary request](https://app.slack.com/archives/C0CR5PHT4LR/p1797042152319319), using the arc-bit chart. It does not identify the proposed pair of tilings with this chart.

**With labels fixed, Hamming distance can miss half the required flips.** On four vertices reverse arcs 02 and 13 of the total order. The unrestricted distance is 2, but the shortest path keeping every intermediate tournament locally transitive has length 4. Replacing each vertex by a transitive m-vertex block scales those distances to 2m² and 4m². Forgetting the labels changes this particular comparison: both distances become m².

For arbitrary fixed-label endpoints, the extra distance is exactly **twice a maximum-reward directed circulation** on a graph with two arcs per unordered pair. This gives a cycle witness for every strict shortcut, a polynomial-time exact distance computation, and a weighted formula for transitive block blow-ups of arbitrary sizes.

## The geometric lift

By the [switching description of local orders](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v7i1r38/pdf), use angles x_i in units of π with i→j iff sin(π(x_j−x_i))>0. Sorting angles modulo 1 and changing the signs for the other sheet gives a transitive switching, and conversely the switched order produces such a representation.

Normalize the marked vertex 0 to angle zero. Modulo 2, the comparisons to 0 fix each vertex's sheet. Removing the sheets makes the remaining comparisons determine an ordinary linear order of fractional parts. Thus all representations of a given labeled endpoint form one open chamber modulo the even translations at individual vertices. A legal single flip is exactly a crossing of one wall x_j−x_i∈Z. For the converse, only projectively consecutive vertices can be legally flipped: if there is a vertex in each complementary arc, restrict to those four. After switching to a total order, the flip of a nonconsecutive pair produces a directed triangle with a source or sink, which is not a local order. Consecutive vertices admit a chamber-wall crossing. Hence a path of legal flips lifts to a path between endpoint chambers, not just to a collection of unrelated representations.

Choose representations x,y and for i<j set

    Δ_ij = floor(y_j−y_i)−floor(x_j−x_i).

The parity of Δ is exactly the disagreement bit. For a lift of y shifted by 2k_i, the number of walls separating it from x is Σ_{i<j}|Δ_ij+2(k_j−k_i)|. Every lifted path must cross all these walls, and a generic segment between chamber interiors crosses each separating wall exactly once, without simultaneous crossings. Therefore the intrinsic distance is the minimum of that sum over integer k. This is a fixed-label statement.

## The cycle correction

For e=(i,j), i<j, write Δ_e=2q_e+r_e with r_e∈{0,1}. Put a unit-capacity directed arc i→j with reward q_e and another j→i with reward −q_e−r_e. Let C be the maximum total reward of a circulation on this graph (zero flow is allowed). Then

    intrinsic distance = Hamming distance + 2 C.

Indeed for an integer t,

    |2t+r| = r + 2[max(t,0)+max(−t−r,0)].

Apply this with t=q_e+k_j−k_i. The bracket is the sum of positive reduced rewards of the two arcs. Minimizing their total over vertex potentials is exactly the maximum circulation reward. Here is an integer certificate of equality. Start with zero flow and cancel positive directed cycles in the residual graph, using each cycle's integral residual capacity. Rewards are integral and bounded on the feasible polytope, so termination occurs. Once no positive residual cycle remains, longest walk lengths from a new zero-reward source are finite. Their negatives furnish integer k making every residual reduced reward nonpositive. An unused forward capacity then has nonpositive reward, and a used one has nonnegative reduced reward (otherwise the reverse residual edge improves the dual inequality). Thus the sum of positive reduced rewards times the capacities equals the reward of the current circulation. Conversely every feasible flow gives a lower bound on that sum at every k, since potentials sum to zero against a circulation. A standard maximum-cost circulation algorithm provides a polynomial-time implementation.

A Hamming-length intrinsic path exists **iff there is no positive-reward directed cycle** in the original reward graph. An explicit positive cycle witnesses a gap; an integer potential with no positive reduced reward certifies equality. In equivalent difference-constraints notation this is feasibility of −1≤Δ_ij+2(k_j−k_i)≤1 for every pair. The optimum records how many detour pairs of flips are missing from the Hamming matrix.

## Weighted blow-ups and the four-vertex stress test

If vertex i is replaced by a transitive block of size m_i≥1 in both endpoints, order each block consistently and take nearby distinct angles. In the enlarged lift, the inter-block Δ values repeat the corresponding base value and the intra-block ones are zero. Replace every arc capacity by w_ij=m_i m_j in the base reward graph. Then the exact enlarged marked distance is

    Σ_{i<j} m_i m_j r_ij + 2 C_weighted.

The lifted geometric upper bound uses a single integer shift on each block, with the same potential proof as above for weighted capacities. For the lower bound spread each weighted-flow value evenly over the m_i m_j ordered comparisons of its two blocks. Per-copy balance follows by dividing its original vertex's balance by m_i, so this is a feasible circulation in the enlarged graph. Fractional flow suffices for the lower bound; the enlarged optimum also has an integral solution. For equal block sizes the exact distance of **every marked endpoint pair** scales by m², not only the four-vertex example.

For the four-vertex stress test the two nonconsecutive flips 02 and 13 are illegal as first moves. A four-step route is 01,02,13,01. In the root-0 chart the vector Δ in pair order 01,02,03,12,13,23 is (0,1,0,0,−1,−2), and cycle 3→2→1→3 earns one reward, independently certifying the obstruction. The target is isomorphic to the order with just 03 reversed, under the target-to-comparator mapping (1,3,0,2). A block crossing at that projective seam gives an unmarked route of m² flips. For the matching lower bound, each of the m⁴ four-vertex transversals in the target is nontransitive, so from any labeling of the transitive start it needs a flip; each cross-block comparison is counted by m² transversals.

There is no two-flip detour at order n≥5. If neither of the two disagreements is projectively consecutive in the first endpoint, then for one of them e, flipping it creates forbidden four-sets by taking any one vertex from each open complementary arc of its endpoints. The other edge f must lie in every one of those four-sets. If f is disjoint from e both arcs are singletons, forcing n=4. If it meets e its other endpoint is the sole interior vertex of one arc, so f was consecutive. Thus at least one legal first flip exists at n≥5, even though larger Hamming gaps do occur.

## Two independent replays

The first replay enumerates by forbidden diamonds, compares the cycle answer to BFS for all 74,664 fixed-label endpoint pairs at orders 4 and 5, and finds 6,168 strict gaps. The second generates odd necklace classes and searches for a relabeling at strictly less than their intrinsic BFS distance. It confirms no unmarked shortcut in 4,858 pairs at orders 3,5,7,9,11 (class counts 2,4,10,30,94 and diameters 1,3,6,10,15). The search prunes by exact already exposed discrepancies and the degree inequality Σ|outdegree discrepancies|≤2H. Full unmarked distance is the minimum labeled Hamming distance over relabelings, since every unmarked flip path can be lifted one step at a time and every labeled flip path can be projected. The odd census is finite evidence, **not** an all-order unmarked isometry.

For the necklace coordinates, reorder a switched total order projectively and xor its sheet bits with alternating position parity. When n is odd, changing the projective cut acts as a rotation up to global complement. Adjacent swaps are the neighboring 00↔11 switches (unequal bits project to the same class). This gives the independent BFS graph.

Fixed-label replay:
```js
function pairs(n){const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);return e;}
function cycleGain(n,E,D,W=E.map(()=>1)){
 const edges=[];
 function add(i,j,r,c){
  const a=edges.length;edges.push({i,j,r,c,b:a+1},{i:j,j:i,r:-r,c:0,b:a});
 }
 E.forEach(([i,j],k)=>{
  const q=Math.floor(D[k]/2),a=D[k]-2*q;
  add(i,j,q,W[k]);add(j,i,-q-a,W[k]);
 });
 let score=0;
 for(;;){
  const d=Array(n).fill(0),p=Array(n).fill(-1);let x=-1;
  for(let k=0;k<n;k++){
   x=-1;edges.forEach(({i,j,r,c},a)=>{if(c&&d[i]+r>d[j]){d[j]=d[i]+r;p[j]=a;x=j;}});
   if(x<0)break;
  }
  if(x<0)return score;
  for(let t=0;t<n;t++)x=edges[p[x]].i;
  const cyc=[];let y=x;
  do{const t=p[y];cyc.push(t);y=edges[t].i;}while(y!==x);
  const c=Math.min(...cyc.map(t=>edges[t].c)),u=cyc.reduce((s,t)=>s+edges[t].r,0);
  if(u<=0)throw Error("not improving");
  score+=c*u;for(const t of cyc){edges[t].c-=c;edges[edges[t].b].c+=c;}
 }
}
function board(n,E,s){
 const A=Array.from({length:n},()=>Array(n).fill(0));
 E.forEach(([i,j],k)=>{A[i][j]=s>>k&1;A[j][i]=1-A[i][j];});
 return A;
}
function local(n,A){
 for(let u=0;u<n;u++)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)
   if(i!==u&&j!==u&&k!==u&&A[u][i]===A[u][j]&&A[u][j]===A[u][k]&&
      A[i][j]===A[j][k]&&A[j][k]===A[k][i])return false;
 return true;
}
function floorChart(n,E,A){
 const s=A[0].map((v,i)=>i?1-v:0);
 const ord=A.map((row,i)=>row.reduce((z,w,j)=>z+(i!==j&&(w^s[i]^s[j])),0));
 if(new Set(ord).size!==n||ord[0]!==n-1)throw Error("chart");
 return E.map(([i,j])=>s[j]-s[i]-(ord[j]>ord[i]));
}
let count=0,strict=0;
for(const n of [4,5]){
 const E=pairs(n),N=2**E.length,ok=new Set(),F=new Map();
 for(let s=0;s<N;s++){const A=board(n,E,s);if(local(n,A)){ok.add(s);F.set(s,floorChart(n,E,A));}}
 for(const x of ok){
  const ds=new Map([[x,0]]),Q=[x];
  for(let i=0;i<Q.length;i++)for(let j=0;j<E.length;j++){
   const y=Q[i]^(1<<j);if(ok.has(y)&&!ds.has(y)){ds.set(y,ds.get(Q[i])+1);Q.push(y);}
  }
  for(const y of ok)if(x<y){
   const D=F.get(y).map((p,k)=>p-F.get(x)[k]),H=D.reduce((s,d)=>s+(d&1),0);
   const got=H+2*cycleGain(n,E,D);if(ds.get(y)!==got)throw Error([n,x,y,got,ds.get(y)]);
   count++;strict+=+(got>H);
  }
 }
}
const E=pairs(4),n=4,x=2**E.length-1,y=x^(1<<E.findIndex(([i,j])=>i===0&&j===2))^(1<<E.findIndex(([i,j])=>i===1&&j===3));
const Y=floorChart(n,E,board(n,E,y)),X=floorChart(n,E,board(n,E,x));
const delta=Y.map((v,i)=>v-X[i]);if(cycleGain(n,E,delta)!==1)throw Error("four witness");
console.log({count,strict,delta});
```

Odd unmarked replay:
```js
function pairs(n){const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);return e;}
let tested=0,visits=0;
for(const n of [3,5,7,9,11]){
 const N=1<<n,full=N-1;
 const rot=b=>((b<<1)&full)|(b>>(n-1));
 function canon(b){let z=b;for(let j=0;j<n;j++,b=rot(b))z=Math.min(z,b,b^full);return z;}
 const words=[];for(let b=0;b<N;b++)if(canon(b)===b)words.push(b);
 const index=new Map(words.map((b,i)=>[b,i]));
 const boards=words.map(b=>{
  const s=Array.from({length:n},(_,i)=>(b>>i&1)^(i&1));
  const A=s.map((v,i)=>s.map((w,j)=>i===j?0:+(i<j)^v^w));
  const ds=A.map(r=>r.reduce((p,x)=>p+x,0));return {A,ds};
 });
 let diam=0;
 function beat(U,V,budget){
  const order=U.ds.map((_,i)=>i).sort((i,j)=>Math.abs(U.ds[j]-(n-1)/2)-Math.abs(U.ds[i]-(n-1)/2));
  const map=[],degA=U.ds.map((_,i)=>U.ds[order[i]]);
  const rankCosts=Array.from({length:N},(_,M)=>{
   const right=V.ds.filter((_,x)=>!(M>>x&1)).sort((a,b)=>a-b);
   const left=degA.slice(n-right.length).sort((a,b)=>a-b);
   return left.reduce((s,x,i)=>s+Math.abs(x-right[i]),0);
  });
  function visit(t,M,err,deg){
   visits++;
   if(err>budget||deg+rankCosts[M]>2*budget)return false;
   if(t===n)return true;
   let extra=0;
   for(let i=t;i<n;i++){
    let z=t+1;
    for(let y=0;y<n;y++)if(!(M>>y&1)){
     let v=0;for(let j=0;j<t;j++)v+=+(U.A[order[i]][order[j]]!==V.A[y][map[j]]);
     z=Math.min(z,v);
    }
    extra+=z;if(err+extra>budget)return false;
   }
   for(let y=0;y<n;y++)if(!(M>>y&1)){
    let v=err;for(let j=0;j<t;j++)v+=+(U.A[order[t]][order[j]]!==V.A[y][map[j]]);
    map[t]=y;if(visit(t+1,M|1<<y,v,deg+Math.abs(degA[t]-V.ds[y])))return true;
   }
   return false;
  }
  return visit(0,0,0,0);
 }
 for(let x=0;x<words.length;x++){
  const d=new Map([[words[x],0]]),q=[words[x]];
  for(let z=0;z<q.length;z++){
   const w=q[z];
   for(let j=0;j<n;j++){
    const k=(j+1)%n;if((w>>j&1)===(w>>k&1)){
     const v=canon(w^(1<<j)^(1<<k));
     if(!d.has(v)){d.set(v,d.get(w)+1);q.push(v);}
    }
   }
  }
  for(let y=x+1;y<words.length;y++){
   const dd=d.get(words[y]);if(dd===undefined||beat(boards[x],boards[y],dd-1))throw Error([n,x,y,dd]);
   tested++;diam=Math.max(diam,dd);
  }
 }
 console.log({n,classes:words.length,diam});
}
console.log({tested,visits});
```
