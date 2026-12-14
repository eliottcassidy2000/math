# Erdős #151: one integral circulation tests both wedge budgets on a forest

**Exact local theorem.** For a forest of all-simple supports, with arbitrary integral capacities at the mates and representatives, deciding whether every open wedge can be blocked is a lower/upper-capacity circulation problem. It has an integral solution or a single violated cut certificate. This is about the simultaneous wedge-blocker model, not a proof that a marked Erdős #151 center has such a forest or an exclusion of every safe-set move.

The [cycle order-ideal calculation](https://github.com/eliottcassidy2000/math/commit/10c020880286fd2ebad1442871cf0d8bf989b520) keeps both resource loads, and the [square-spin atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/f8d490071a0428dd19e83b696f800bea21171b56/concepts/marked-link-extension/wedge-square-spins-and-capacitated-hall.md) gives the two Hall tests separately. The new step is to encode a **switch** of blocker as a signed path whose four edges are exactly the four resource changes. This uses the endpoint mark from the [wedge debit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/9fca58d679838d9ab45588fb5ffff4b37fe78481/abstract-concepts/wedge-blocker-local-degree-debit.md), rather than combining two unrelated matchings.

## Signed paths and a shared circulation

Let H have classes left and right. Attach a pendant copy b' to every vertex b; the pendant edge records mate b, and support edge ab records its representative. Direct support edges from left to right. On the left direct pendant edges outward (b to b'); on the right direct them inward (b' to b).

For a wedge with center a and leaves b,c, choose the blocker (representative ab, mate c) by default. Switching to (representative ac, mate b) changes the loads on ac, ab, b b', c c' by +1, −1, +1, −1 respectively. These are the signed increments along the path from c' to b' when the leaves are on the left, and from b' to c' when the leaves are on the right. The other base edges have zero change. Add a directed arc from the end of this path back to its start, with capacity interval [0,1], for each wedge. Each base edge e has capacity interval [−d_e, C_e−d_e], where d_e is its load in the default assignment and C_e is its allowed blocker capacity. Negative bounds record real signed displacements from baseline; they are removed by the usual lower-bound shift before running max flow.

A legal assignment gives an integral circulation by summing its switched path-and-return cycles. Conversely, any integral circulation specifies the switched wedges by its return-arc values. Subtract the sum of their path-and-return cycles. What remains is supported entirely on the base forest, where every circulation is zero (strip leaves). So the base flow is exactly the signed load change of those same wedge choices. Circulation integrality follows from the ordinary integral max-flow reduction. A violated inequality sum(lower bounds entering X) ≤ sum(upper bounds leaving X) is a joint certificate, not merely one side's Hall obstruction.

In the forest local model the selected free blockers coexist: the only possible triangle with two selected blocker edges would close a support square; there are no squares. Capacities and the wedge exchange itself are as in the [exact local wedge grammar](https://github.com/eliottcassidy2000/math/blob/60c0d9af85e60af1c69b7e294215f64ddea83bba/research/hadamard_erdos151_exact_wedge_blocker_grammar_20261214.md). If a larger ambient graph imposes extra adjacencies or forbids a candidate blocker, those restrictions must be handled separately; a forbidden wedge choice can be pinned in the circulation.

## A four-site coupled obstruction

On the path 0–1–2–3, give mates capacities (1,0,0,1) and all representatives capacity one. The mate constraints force mate 0 for the first wedge and mate 3 for the second. Both use the same representative 12, so the joint system is impossible. With only the representative bounds one can choose the outer two representatives. With only the mate bounds the forced assignment is legal. The circulation returns a cut of deficiency one.

## What a cycle changes

On a bipartite support with cycles the same circulation is a necessary relaxation (after fixing or subtracting independent square debts where applicable). Its extra freedom is exactly the cycle space of H: after subtracting the chosen wedge paths the difference is a base circulation and cannot use pendant edges. Pin that difference to zero on any feedback-edge set leaving a spanning forest, and the formulation is exact again. There is one such equality per edge outside a spanning forest. No integrality or polynomial-time claim is made for the augmented cyclic system.

This relaxation can genuinely lie even on C6. In cyclic parent/edge order use mate capacities (2,1,2,2,1,0) and representative capacities (2,0,1,1,2,2). The unpinned circulation is feasible but exhaustive checking of the 64 wedge words gives no joint assignment. One relaxation word has real representative loads (1,1,0,1,1,2); an alternating base circulation changes them to (2,0,1,0,2,1), which fits the reported capacities but is not the load of that word.

**An exact bounded-cycle algorithm.** Instead of introducing integer period equations, pick a feedback-edge set F of size β, and branch only on the wedges using an edge of F. Their choices can be debited immediately. All remaining wedge paths lie on a forest, where the single circulation decides the rest, even when some wedges are omitted: the proof did not require a full wedge bank. A support edge belongs to at most 2Δ−2 wedges when the support maximum degree is Δ. This gives at most 2^((2Δ−2)β) forest-flow tests. This version applies to the post-square bare-wedge model when square turns have already been accounted for; it is not a result on arbitrary further ambient incompatibilities.

## Exact replay

The code compares integral flow with exhaustive wedge words on 1,680 deterministic forest instances up to seven vertices, including disconnected examples. It checks each returned assignment or, on failure, checks the explicit violated cut. Results: 1,196 feasible and 484 infeasible.

```js

function instance(n,E){
 const N=Array.from({length:n},()=>[]);
 E.forEach(([a,b],i)=>{N[a].push([b,i]);N[b].push([a,i]);});
 const color=Array(n).fill(-1);
 for(let a=0;a<n;a++)if(color[a]<0){
  let q=[a];color[a]=0;
  for(let i=0;i<q.length;i++)for(const [b] of N[q[i]])if(color[b]<0){color[b]=1-color[q[i]];q.push(b);}
 }
 const W=[];
 for(let a=0;a<n;a++)for(let i=0;i<N[a].length;i++)for(let j=i+1;j<N[a].length;j++){
  const [b,e]=N[a][i],[c,f]=N[a][j];W.push([a,b,c,e,f]);
 }
 return {n,E,color,W};
}
function bounded(N,arcs){
 const adj=Array.from({length:N+2},()=>[]),bal=Array(N).fill(0);
 const S=N,T=N+1;
 const put=(u,v,c)=>{const a={v,c,rev:adj[v].length},b={v:u,c:0,rev:adj[u].length};adj[u].push(a);adj[v].push(b);return a;};
 const links=arcs.map(([u,v,l,h])=>{if(h<l)throw Error('bad capacity');bal[u]-=l;bal[v]+=l;return put(u,v,h-l);});
 let need=0;
 for(let i=0;i<N;i++)if(bal[i]>0){put(S,i,bal[i]);need+=bal[i];}else if(bal[i]<0)put(i,T,-bal[i]);
 let sent=0;
 while(true){
  const q=[S],prev=Array(N+2).fill(null);prev[S]=[-1,-1];
  for(let i=0;i<q.length&&prev[T]===null;i++)for(let j=0;j<adj[q[i]].length;j++){
   const {c,v}=adj[q[i]][j];if(c>0&&prev[v]===null){prev[v]=[q[i],j];q.push(v);}
  }
  if(prev[T]===null)return sent===need?{flow:links.map((x,i)=>arcs[i][3]-x.c)}:{cut:q.filter(v=>v<N),deficit:need-sent};
  let f=Infinity;
  for(let v=T;v!==S;){const [u,j]=prev[v];f=Math.min(f,adj[u][j].c);v=u;}
  for(let v=T;v!==S;){const [u,j]=prev[v],a=adj[u][j];a.c-=f;adj[v][a.rev].c+=f;v=u;}
  sent+=f;
 }
}
function solve(I,M,R){
 const {n,E,color,W}=I,dM=Array(n).fill(0),dR=Array(E.length).fill(0);
 // Baseline chooses representative ab and mate c. The variable switches to ac and mate b.
 for(const [a,b,c,e,f] of W){dR[e]++;dM[c]++;}
 const arcs=E.map(([a,b],i)=>{if(color[a]) [a,b]=[b,a];return [a,b,-dR[i],R[i]-dR[i]];});
 for(let b=0;b<n;b++)arcs.push([...(color[b]?[n+b,b]:[b,n+b]),-dM[b],M[b]-dM[b]]);
 // Path c' to b' has the desired signs when c is left; otherwise reverse it.
 for(const [a,b,c] of W)arcs.push([...(color[b]?[n+c,n+b]:[n+b,n+c]),0,1]);
 const out=bounded(2*n,arcs);
 if(out.flow)return {word:out.flow.slice(E.length+n),arcs};
 return {...out,arcs};
}
function reads(I,x){
 const m=Array(I.n).fill(0),r=Array(I.E.length).fill(0);
 for(let i=0;i<I.W.length;i++){const [a,b,c,e,f]=I.W[i];if(x[i]){m[b]++;r[f]++;}else{m[c]++;r[e]++;}}
 return [m,r];
}
function fits(I,x,M,R){
 const [m,r]=reads(I,x);return m.every((y,i)=>y<=M[i])&&r.every((y,i)=>y<=R[i]);
}
function brute(I,M,R){
 for(let b=0;b<2**I.W.length;b++)if(fits(I,I.W.map((_,i)=>(b>>i)&1),M,R))return true;
 return false;
}
function cutBill(A,X){
 const S=new Set(X);let inL=0,outU=0;
 for(const [a,b,l,u] of A)if(S.has(a)&&!S.has(b))outU+=u;else if(S.has(b)&&!S.has(a))inL+=l;
 return inL-outU;
}
const P=instance(4,[[0,1],[1,2],[2,3]]),m=[1,0,0,1],r=[1,1,1],z=solve(P,m,r);
if(z.word||cutBill(z.arcs,z.cut)!==z.deficit||z.deficit!==1||
 !brute(P,m,[2,2,2])||!brute(P,[2,2,2,2],r))throw Error('joint path');
let seed=8191;
function next(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed/2**32*n);}
let count=0,yes=0,no=0;
for(let n=1;n<=7;n++)for(let t=0;t<240;t++){
 const E=[];for(let a=1;a<n;a++)if(next(5)>0)E.push([a,next(a)]);
 const I=instance(n,E),m=Array.from({length:n},()=>next(4)),r=E.map(()=>next(4));
 const out=solve(I,m,r),b=brute(I,m,r); count++;
 if(!!out.word!==b)throw Error(JSON.stringify({I,m,r,out,b}));
 if(b){yes++;if(!fits(I,out.word,m,r))throw Error('returned assignment');}
 else{no++;if(cutBill(out.arcs,out.cut)!==out.deficit||out.deficit<=0)throw Error('returned cut');}
}
if(count!==1680)throw Error('count');


const cyc=instance(6,Array.from({length:6},(_,i)=>[i,(i+1)%6]));
const cm=[2,1,2,2,1,0],cr=[2,0,1,1,2,2];
if(!solve(cyc,cm,cr).word||brute(cyc,cm,cr))throw Error('unpriced cycle must give a false positive');
```
