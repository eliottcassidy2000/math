# Cubic triangular-pinch sewing: matching affine twist support and exact Gram matrix

Use the [physical mixed-edge ribbon and square dictionary](https://github.com/eliottcassidy2000/math/blob/18a5300cb6e148236f5d1b2be724488dbd606ed8/research/shannon-erdos151-triangular-pinch-ribbon-and-square-low-edge-coupling.md). This result concerns the abstract all-pinched cubic triangle-module model (not necessarily realized by every global graph). We ask for an all-high NAE coloring in which every mixed pinch triangle already has two opposite high colors.

Let H be a connected simple cubic graph on n vertices, m=3n/2 edges. At each vertex the three high edges of the corresponding triangle are the three angles between its three incident named edges. At each edge e=uv, the physical matching of the two angles containing e at u to the analogous two at v has two choices; assign a twist bit t_e. For fixed t, every cross-matched angle pair must receive opposite colors.

## Exact matching-phase dictionary

Each NAE triangle has one meeting site of its two majority edges. The choices of the equal-hearing site must pair across a pinch (two equal local colors on one side forces two equal local colors at the other, since both cross pairs are opposite). Therefore they form a perfect matching M of cubic H. Given M, one phase s_v per module chooses its majority color. At a pinch e in M the two majority pairs impose s_u xor s_v=1, independent of t_e. At a pinch outside M, each of its two angles consists of one majority and one minority; their relative order depends only on M and the fixed named ordering. Thus exactly one t_e works for any given pair s_u,s_v. In equations, for e not in M, t_e=s_u xor s_v xor b_M(e) for a fixed bit b_M(e).

Consequently the twist support S_M is an affine subspace of F2^m of exact size
|S_M|=2^(n-1).
There are 2^(n/2) phase assignments satisfying the M edge constraints, 2^(n/2) arbitrary twists on M, and a common global complement gives exactly two phase preimages per admitted t because H is connected. In particular a matching exists as a purely graph criterion but generally does NOT imply every sewing works. For a connected n-vertex cubic graph the proportion of all twists admitting this fixed matching is 2^(-n/2-1).

## Pairwise intersection formula, all pairs intersect

Given matchings M,N, set D=M△N, a disjoint union of alternating even cycles, U=(V,M∪N), Q=(V,E\D), and c_Q,c_U their respective connected-component counts (including isolates if any). Define the GF2 matrix R with one row for each alternating cycle C of D, one column for each component K of Q, and entry |V(C)∩V(K)| mod 2. Let r=rank R, j=|M∩N|.

Then
|S_M∩S_N|=2^(c_Q-r+c_U+j-2).

Proof: let s_M,s_N be valid module majority phases, and d=s_M xor s_N. Set delta_v=1 iff M and N pick different edges at v; delta is the indicator of vertices lying in D. Put x=d xor delta. On a common matching edge, both phase differences are one, so x is constant there. On an edge outside both matchings, swapping the chosen local edge changes the majority/minority ordering of the two available angles iff delta_v=1. Equality of their required twist bits gives x_u=x_v. These are exactly all edges of Q, so x is one bit per Q-component.

Along M-only edges s_M changes by one. Along N-only edges s_M changes by 1 xor d_u xor d_v. Consistency around each even alternating cycle requires xor of d over its vertices zero, equivalently xor of x because the cycle length is even. This is precisely R x=0. There are 2^(c_Q-r) x choices. For each, propagated s_M has one free phase per component of U (the common matched edges and alternating cycles), hence 2^c_U choices; s_N follows. Twists off M∩N are determined, while j common edges have arbitrary twists. Each resulting twist admits exactly four ordered phase pairs (global complement independently for M and N). This proves the formula. In particular all pairs intersect, including nonempty overlaps caused by common-edge twist freedom, not independent Bernoulli events.

## Exact K3,3 / cube / Petersen counts

The incidence Gram matrix of the indicator vectors 1_(S_M) now has diagonal 2^(n-1) and off-diagonal given by the formula. For K3,3 all 15 distinct unordered matching pairs overlap in four twist words, so its 6x6 Gram matrix is 28I+4J. For Petersen all 15 distinct matching pairs overlap in 16 words, giving 496I+16J. For the cube's nine matchings the off-diagonal overlap is 16 for the 12 pairs differing on one alternating square (two common edges), and 8 for the other 24 pairs; diagonal 128. This is a literal Gram matrix of relational compatibility, not a numerical analogy.

Exhaust all twists with the following result (the histogram counts number of twists having exactly the indicated number of compatible perfect matchings):
- K3,3, 512 twists; 6 perfect matchings; histogram {0:360,1:126,2:18,3:2,4:6}. All 512 ribbon circuit systems have even cycles (H bipartite), yet only 152 admit a full face-compatible coloring.
- Cube, 4096 twists; 9 matchings; histogram {0:3200,1:726,2:108,3:46,4:12,5:3,9:1}. All circuit systems are even but only 896 admit full coloring.
- Petersen, 32768 twists; 6 matchings; histogram {0:29916,1:2652,2:180,3:20}. 18,422 have every ribbon circuit even; only 2,852 admit full coloring, so 15,570 even-circuit cases still have a face/phase constraint.

Thus there is a distinct obstruction beyond bipartite phase circuits, visible already in K3,3 and the cube. On a given physical host we may relax selected mixed edges by paying lower-page correction slots, which are paired only on literal squares as shown in the preceding theorem. The abstract sewing census alone is not a host counterexample.

## Compact reproducible enumeration

```js
const graphs={K33:Array.from({length:9},(_,i)=>[Math.floor(i/3),3+i%3]),cube:Array.from({length:8},(_,i)=>[0,1,2].map(j=>[i,i^(1<<j)])).flat().filter(([a,b])=>a<b),Petersen:[...Array.from({length:5},(_,i)=>[i,(i+1)%5]),...Array.from({length:5},(_,i)=>[i,i+5]),...Array.from({length:5},(_,i)=>[i+5,5+(i+2)%5])]};
function compute(E){
 let n=1+Math.max(...E.flat()),m=E.length,I=Array.from({length:n},(_,i)=>E.map(([u,v],k)=>u===i||v===i?k:-1).filter(k=>k>=0)),angles=new Map;
 for(let u=0;u<n;u++)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)angles.set(u+":"+I[u][i]+","+I[u][j],angles.size);
 let angle=(u,e,f)=>angles.get(u+":"+Math.min(e,f)+","+Math.max(e,f));
 let ends=E.map(([u,v],e)=>[I[u].filter(x=>x!==e).map(f=>angle(u,e,f)),I[v].filter(x=>x!==e).map(f=>angle(v,e,f))]),mats=[];
 function pm(mask,es){if(!mask){mats.push(es.slice());return}let u=0;while(!(mask>>u&1))u++;for(let e of I[u]){let[a,b]=E[e],v=a===u?b:a;if(mask>>v&1)pm(mask^(1<<u)^(1<<v),[...es,e])}}
 pm((1<<n)-1,[]);
 let cnt=new Uint16Array(1<<m),supports=[];
 for(let M of mats){let matched=Array(n),S=new Set;for(let e of M){let[u,v]=E[e];matched[u]=matched[v]=e}let free=M.reduce((r,e)=>r|1<<e,0);
  for(let s=0;s<1<<(n-1);s++){if(M.some(e=>{let[u,v]=E[e];return(s>>u&1)===(s>>v&1)}))continue;let t=0;
   for(let e=0;e<m;e++)if(!(free>>e&1)){let[u,v]=E[e],A=I[u].filter(x=>x!==e),B=I[v].filter(x=>x!==e),x=(s>>u&1)^Number(A[0]!==matched[u]),y=(s>>v&1)^Number(B[0]!==matched[v]);if(x===y)t|=1<<e}
   for(let f=free;;f=(f-1)&free){S.add(t|f);if(!f)break}
  }if(S.size!==2**(n-1))throw Error("size");for(let t of S)cnt[t]++;supports.push(S);
 }
 let hist={},even=0,evenBad=0,pairHist={};
 for(let i=0;i<supports.length;i++)for(let j=i+1;j<supports.length;j++){let k=[...supports[i]].filter(x=>supports[j].has(x)).length;pairHist[k]=(pairHist[k]||0)+1}
 for(let t=0;t<1<<m;t++){let adj=Array.from({length:3*n},()=>[]);for(let e=0;e<m;e++){let[A,B]=ends[e],flip=t>>e&1;for(let j=0;j<2;j++){let a=A[j],b=B[j^flip];adj[a].push(b);adj[b].push(a)}}
  let seen=new Uint8Array(3*n),ok=true;for(let i=0;i<3*n;i++)if(!seen[i]){let q=[i];seen[i]=1;for(let j=0;j<q.length;j++)for(let k of adj[q[j]])if(!seen[k]){seen[k]=1;q.push(k)}if(q.length%2)ok=false}
  if(ok){even++;if(!cnt[t])evenBad++}else if(cnt[t])throw Error("impossible");hist[cnt[t]]=(hist[cnt[t]]||0)+1;
 }
 return{n,m,matchings:mats.length,hist,pairHist,even,evenBad,good:(1<<m)-hist[0]};
}
for(let[k,E] of Object.entries(graphs))console.log(k,compute(E));
```

## Uniform exponential obstruction to all-high-only protection

For any connected cubic H, write p(H) for its number of perfect matchings. The fraction of twist words admitting the strict all-high protection is at most p(H) 2^(-n/2-1) by the affine support sizes. The number of ordered pairs of perfect matchings is exactly the number of directed cycle covers of H having only even cycles (a doubled matching edge is a 2-cycle; each alternating component has two possible alternating assignments, equivalently two orientations). Thus p(H)^2 <= permanent(A_H) for the ordinary 0/1 adjacency matrix. By [Brégman's permanent bound, in Radhakrishnan's entropy proof](https://doi.org/10.1006/jcta.1996.2727), permanent(A_H)<=6^(n/3), so the admissible fraction is at most (1/2)*(3/4)^(n/6). This decreases exponentially even when H is bipartite and every ribbon circuit is even. Consequently a uniform proof for large pinched cores cannot hope simply to make every mixed triangle safe using opposite high colors. It must spend lower-page correction capacity; the preceding square-incidence theorem supplies its exact collision geometry. This is an abstract uniform twist upper bound, not an assertion that physical hosts realize uniformly random twists.
