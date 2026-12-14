# Exact budgets for two-page overlapping prime-driver reads

[Euler's signed-cut dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/be2ee81e3f6edd07272ce2b133fca8581f7c0e11/cards/marked-ray-escape/gilbreath-overlapping-band-prefix-cut.md) makes general overlapping interval support inference NP-hard. There is a polynomial middle class strictly larger than nested/disjoint reads: **the crossing graph of the observed intervals may be any bipartite graph**. The optimum is a shortest-path matching on a plane dual. It can be used lane by lane in [moving-band projection](https://github.com/eliottcassidy2000/math/blob/89b91bf90ab39d901d3d8c9d3295e8e7d22cb1db/research/gilbreath_moving_driver_bands_face_projection_and_sharp_budget_20261214.md) when the lanes have independent unknowns.

## The two-page theorem

Let x_1,…,x_n be a lane of binary driver bits with nonnegative rational costs w_i. A hard interval read gives the XOR over positions l+1,…,r, denoted y(l,r). Draw prefix vertices 0,…,n in order on a line and put an edge from l to r for that read. Intervals with distinct alternating endpoints are adjacent in the crossing graph. After duplicate checks, color this graph with two colors if possible. Draw the chords of one color on the upper half-plane and those of the other color on the lower; the paid driver edges (i−1,i) run along the spine. Touching at an endpoint is legal. This gives a plane multigraph G even when arbitrarily many pairs of observations cross. For example, early starts of a nested first group, followed by all starts of a nested second group, then their ends in the two respective reverse orders, realize arbitrarily large complete bipartite crossing graphs.

Put the observed parity y on each chord and preferred parity zero on each spine edge; call the resulting label b_e. A face is marked when the XOR of b around its boundary walk is one. Use the outer face too, and count bridges twice when they are traversed twice. Let T be the marked faces. Form the dual G* and **delete from it every dual edge corresponding to an observed chord**. Give the other dual edges their spine costs w_i.

The exact least feasible paid weight is the minimum T-join cost on this remaining dual. A T-join is an edge set of odd degree precisely at T. The transcript is inconsistent exactly when some connected component of the remaining dual has an odd number of marked faces. Thus no big penalty or integer relaxation is necessary.

**Proof.** Write z_i for prefix XOR, z_0=0. For a legal assignment let d_e=b_e XOR z_u XOR z_v on edge e=uv. The set of edges with d_e=1 uses only spine edges, and its odd face degrees are exactly T, since the vertex terms sum to zero on any face boundary. Its cost is exactly the paid weight. Conversely take a dual T-join and interpret it as a spine-supported disagreement d. Then b XOR d sums to zero around every face. In a connected plane graph the face boundaries span the binary cycle space (including the standard loop/parallel-edge interpretation); hence b XOR d has a vertex potential. Integrate it from z_0=0 along a spanning tree, and use x_i=z_i XOR z_(i−1) as the attaining witness. A component with even marked set always permits a T-join by pairing marks and connecting the pairs. For minimum cost, use minimum-weight perfect matching on the marked faces with shortest-path metric of the allowed dual, separately in each component. XOR of matched shortest paths is a T-join of no greater cost. Conversely any T-join decomposes into terminal-to-terminal paths and cycles, which proves the opposite inequality. This is the standard [Edmonds–Johnson T-join matching reduction](https://research.ibm.com/publications/matching-euler-tours-and-the-chinese-postman); the interval-to-two-page construction and the deletion of hard read edges supply the model-specific step.

The graph size is O(n+m) once an embedding is given; constructing the crossing graph by comparison takes O(m²) for m reads. The geometry is independent of the observed bits and may be reused across multiple lanes. Bipartiteness of the crossing graph is sufficient, not necessary: any planar embedding of the entire spine-plus-chord graph lets the same decoder work. This is an exact weighted lower bound and witness for **supplied** reads; the algorithm neither derives the reads from prime labels at no cost nor guarantees the actual next gap fits.

A minimal crossed fixture is x_1 XOR x_2=1, x_2 XOR x_3=1 with costs (4,9,4). The optimum is 101 with cost 8, not the tempting one-mark choice 010 of cost 9. The four prefix sites are the crossing XOR cell: their unary endpoint phases must be retained until both observations have been glued.

## Archive transfers and replay

[Tournament tiling transpose](https://github.com/eliottcassidy2000/math/blob/3dc71a69ec7daf1d45a4dca651e8ebeb32cea4d8/04-computation/tiling_proofs.py) suggested treating the upper and lower pages as separate embeddings of a common spine rather than imposing a single noncrossing picture. [The Erdős 592 graded quotient](https://github.com/eliottcassidy2000/math/blob/96644bad36a95f6f1ad512c93a291f570b484c6c/04-computation/erdos592_invariant_quotient_macmini_s1.py) suggested preserving a local compatibility label until the relevant cycles close; here those labels are face frustrations. [The paired Fibonacci/Lucas archive sieve](https://github.com/eliottcassidy2000/math/blob/4d25a72bc40151969d17278d86267d9c194ecb01/04-computation/fib_lucas_primes_s90bo.py) suggested testing the two complementary projections independently before combining them. These transfers do not turn the signed graph into an arithmetic shtuka or establish Chan–Pak.

Exact replay on 1,024 sampled short weighted two-page transcripts, including 620 with crossings and 567 inconsistent. It compares brute primal assignments against brute allowed dual subsets, and also checks the explicit crossed fixture; the proof, not the replay, establishes the polynomial matching algorithm.

```js
function cost(n,reads,w){
 const ed=w.map((x,i)=>[i,i+1,0,0]).concat(reads);
 const adj=Array.from({length:n+1},()=>[]);
 ed.forEach(([l,r,c,s],i)=>{adj[l].push([2*i,s===0?0:s===1?1:5,(s===1?1:-1)*(r-l)]);adj[r].push([2*i+1,s===0?3:s===1?2:4,(s===1?-1:1)*(r-l)]);});
 const nxt=[];
 for(const a of adj){a.sort((x,y)=>x[1]-y[1]||x[2]-y[2]);a.forEach((d,i)=>nxt[d[0]^1]=a[(i+a.length-1)%a.length][0]);}
 let F=0,face=[];
 for(let d=0;d<2*ed.length;d++)if(face[d]===undefined){let e=d;do{face[e]=F;e=nxt[e];}while(e!==d);F++;}
 if(F!==ed.length-n+1)throw Error("embedding");
 let demand=0,msk=[];
 ed.forEach(([l,r,c,s],i)=>{const z=(1<<face[2*i])^(1<<face[2*i+1]);if(s&&c)demand^=z;if(!s)msk[i]=z;});
 let primal=Infinity,dual=Infinity;
 for(let p=0;p<1<<n;p++){
   let t=0,value=0;
   for(let j=0;j<n;j++)if(p>>j&1){t^=msk[j];value+=w[j];}
   if(t===demand)dual=Math.min(dual,value);
   const z=i=>i===0?0:(p>>(i-1)&1);
   if(reads.every(([l,r,c])=>(z(l)^z(r))===c)){
     let y=0;for(let j=0;j<n;j++)if(z(j)^z(j+1))y+=w[j];primal=Math.min(primal,y);
   }
 }
 if(primal!==dual)throw Error(JSON.stringify({reads,w,primal,dual}));
 return primal;
}
const cross=([a,b],[c,d])=>a<c&&c<b&&b<d||c<a&&a<d&&d<b;
let seed=37213;const rand=(m)=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%m;
let checked=0,crossing=0,impossible=0;
for(let trial=0;trial<1024;trial++){
 const n=3+(rand(19)%6),R=[],w=Array.from({length:n},()=>1+(rand(101)%11));
 for(let j=0;j<28&&R.length<10;j++){
   let l=rand(n+1),r=rand(n+1),s=1+rand(53)%2,c=rand(79)%2;
   if(l===r)continue;if(l>r)[l,r]=[r,l];
   if(R.some(q=>q[0]===l&&q[1]===r||q[3]===s&&cross(q,[l,r])))continue;
   R.push([l,r,c,s]);
 }
 if(R.some(a=>R.some(b=>cross(a,b))))crossing++;
 if(cost(n,R,w)===Infinity)impossible++;
 checked++;
}
if(cost(3,[[0,2,1,1],[1,3,1,2]],[4,9,4])!==8)throw Error("weighted crossing");
console.log({checked,crossing,impossible});
```
