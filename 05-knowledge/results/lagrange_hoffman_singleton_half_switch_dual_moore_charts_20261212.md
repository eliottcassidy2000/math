# One parity half of the Hoffman–Singleton switch graph has two Moore edge charts

[Hardy reconstructs the physical graph from the whole switch graph](https://github.com/eliottcassidy2000/math/blob/baaddd9baf73eff9af30ad32321ab1288b68d921/05-knowledge/results/hardy_hoffman_singleton_switch_reconstructs_moore_graph_20261212.md). One parity half alone also reconstructs a Hoffman–Singleton graph from its two-step adjacency, but it no longer singles out the physical incidence chart. It has **two intrinsic families of 175 maximum cliques**, only one consisting of the physical-edge stars of matchings. The other independently reconstructs a Hoffman–Singleton edge geometry. Connecting unlike cliques whose overlap is one produces a second 350-node bipartite graph with the same spectrum as the full physical switch. The checks below do not claim that the two bipartite graphs are isomorphic, or that the half graph has an automorphism exchanging its two chart families.

## The single-half dictionary

Let G be the graph on one parity half of size 175, linking states with a common switch neighbor. By the [two-step incidence identity](https://app.slack.com/archives/C0CR5PHT4LR/p1797068300982949?thread_ts=1797042152.319319&cid=C0CR5PHT4LR), this means sharing one physical edge. Exact clique enumeration in G gives no cliques larger than 10 and exactly 350 of size 10. Precisely 175 are the physical stars; 175 are not. Within each family two different cliques overlap in zero or one state. Across families their overlaps are zero, one, or two; the size-two overlap graph is connected and bipartite. Thus its two parity classes recover the two chart families intrinsically, up to exchange.

For either family let R be the graph on its 175 cliques, linking cliques with one shared state. The polynomial

    L = (R²−9R−50I−40J)/20

is a 0/1 adjacency. It inverts [the physical compatibility polynomial](https://app.slack.com/archives/C0CR5PHT4LR/p1797068314733109?thread_ts=1797042152.319319&cid=C0CR5PHT4LR) on the four eigenvalues. The exact replay checks the stronger structural assertion: for every adjacent pair of L-vertices, the pair and their common neighbors form a seven-clique; there are exactly 50 such seven-cliques, and each L-vertex is in exactly two. Intersecting the seven-cliques yields a 50-vertex 7-regular graph H with H²=6I+J−H, so H is Hoffman–Singleton by [uniqueness of the degree-seven Moore graph](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf). The same polynomial and check even work on G itself, without finding the chart families. Thus either chart and the half-state geometry all give the same Moore type, but with different elements playing the edge roles.

## A second switch spectrum from cross-clique overlap

Index the two chart families separately and put C_{ij}=1 exactly for a cross-family intersection of size one. If R_0,R_1 are the respective intra-family intersection graphs, exact counting gives

    CCᵀ = 10I+R_0,   CᵀC = 10I+R_1.

In particular C is 10-regular. Both R_i are the compatible-edge graph of the recovered Hoffman–Singleton line graph, checked by the same polynomial identity (or by expanding the direct line-graph compatibility counts). Their spectra are 90 once, 15 with multiplicity 21, −1 with multiplicity 125, and −10 with multiplicity 28. Thus the bipartite graph with off-diagonal block C has spectrum ±10, ±5, ±3 and 0 with the same multiplicities as Hadamard's switch. The construction uses only one half and no physical edge labels after the half graph is built.

## Exact replay

Adapted from [Hadamard's matching enumeration](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f). The greedy coloring gives a valid upper bound on how many vertices can be appended to the current clique, so the exhaustive search cannot omit a clique of size at least ten. Change the half filter to parity one for the second independently checked half (8,154 and 8,185 clique search nodes respectively).

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');

const em=S.map(v=>v.reduce((s,i)=>s|bits[i],0n)),vm=S.map(v=>v.reduce((s,i)=>s|(1n<<BigInt(E[i][0]))|(1n<<BigInt(E[i][1])),0n));
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
const par=Array(n).fill(-1);par[0]=0;let que=[0];for(const a of que)for(let b=0;b<n;b++)if(pc(em[a]&em[b])===1&&pc(vm[a]&vm[b])===2&&par[b]<0){par[b]=1-par[a];que.push(b);}
const U=que.filter(i=>par[i]===0),k=U.length,bs=U.map((_,i)=>1n<<BigInt(i)),lookup=new Map(bs.map((b,i)=>[b,i]));
const V=U.map((a,i)=>U.reduce((s,b,j)=>i!==j&&pc(em[a]&em[b])===1?s|bs[j]:s,0n));
let found=0,common=0,max=0,walks=0;const hist={};
const CS=[];
function cliqueWalk(P,Q,anchor,s=0n){
 walks++;
 if(Q>=10){CS.push([s,anchor]);found++;if(anchor)common++;hist[Q]=(hist[Q]??0)+1;if(Q>max)max=Q;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=lookup.get(k);order.push(j);color.push(c);left^=k;B&=~(k|V[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q+color[i]<10)return;let j=order[i];cliqueWalk(P&V[j],Q+1,anchor&em[U[j]],s|bs[j]);P^=bs[j];}
}
cliqueWalk((1n<<BigInt(k))-1n,0,(1n<<BigInt(E.length))-1n);
console.log({found,common,walks,max,hist});

if(k!==175||found!==350||common!==175||max!==10)throw Error("half clique count");
const both=[CS.filter(x=>x[1]),CS.filter(x=>!x[1])];
const cc=both[0].map(([a])=>both[1].map(([b])=>+(pc(a&b)===1)));
for(let side=0;side<2;side++){
 const B=side?cc.map((_,i)=>cc.map(r=>r[i])):cc;
 const C=both[side];
 for(let i=0;i<k;i++)for(let j=0;j<k;j++)
  if(B[i].reduce((s,x,u)=>s+x*B[j][u],0)!==(i===j?10:+(pc(C[i][0]&C[j][0])===1)))throw Error("cross Gram");
}
const seen=new Set([0]),queue=[0];
for(const x of queue){const side=+(x>=k),s=both[side][x%k][0];
 for(let j=0;j<k;j++)if(pc(s&both[1-side][j][0])===2){
  const b=j+(1-side)*k;if(!seen.has(b)){seen.add(b);queue.push(b);}
 }
}
if(seen.size!==350)throw Error("clique families not intrinsic");

function checkMoore(R){
 const n=R.length;
 const L=R.map((z,i)=>z.map((v,j)=>(z.reduce((s,w,k)=>s+w*R[k][j],0)-9*v-50*+(i===j)-40)/20));
 if(L.some((row,i)=>row[i]||row.some(v=>v!==0&&v!==1)))throw Error("not 0-1");
 const stars=new Map();
 for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(L[i][j]){
  const T=L[i].flatMap((a,k)=>(a&&L[j][k])||k===i||k===j?[k]:[]);
  if(T.length!==7||T.some(a=>T.some(b=>a!==b&&!L[a][b])))throw Error("star");
  stars.set(T.join(","),T);
 }
 const E=[...stars.values()],H=E.map((a,i)=>E.map((b,j)=>+(i!==j&&a.some(v=>b.includes(v)))));
 if(E.length!==50||L.some((_,i)=>E.filter(s=>s.includes(i)).length!==2))throw Error("line chart");
 for(let i=0;i<50;i++)for(let j=0;j<50;j++){
  const sum=H[i].reduce((s,x,k)=>s+x*H[j][k],0);
  if(sum!==(i===j?7:1-H[i][j]))throw Error("Moore identity");
 }
}
for(const S of both)checkMoore(S.map(([a],i)=>S.map(([b],j)=>+(i!==j&&pc(a&b)===1))));
checkMoore(V.map(v=>U.map((_,i)=>Number(v>>BigInt(i)&1n))));

```
