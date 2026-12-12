# The Hoffman–Singleton switch square has exactly two neighborhood banks

[Hadamard's 350-state Hoffman–Singleton switch graph](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f) is bipartite, with 175 matchings per side. [Hardy's reconstruction](https://github.com/eliottcassidy2000/math/commit/baaddd9baf73eff9af30ad32321ab1288b68d921) uses the full switch graph. The square alone has a precise ambiguity: **on a fixed parity split it has exactly two unordered banks of one-step neighborhoods** on a chosen side. One bank is the usual opposite-state neighborhoods; the other consists of the state sets containing each of the 175 physical edges. Both give binary square roots with the same full squared matrix on the same 350 labeled vertices, and the roots are isomorphic.

## Why exactly two

Let A=[[0,X],[X^T,0]], with X the original 0/1 switch incidence. Then A² has complementary blocks XX^T and X^TX. Take B=XX^T. It has diagonal 10 and off-diagonal entries 0 or 1 since the switch graph has no 4-cycles. Put G=B−10I. Its edges are two-step switch walks, equivalently pairs of same-side states that share a physical edge.

For any simple bipartite adjacency on this fixed split squaring to A², each column of its incidence matrix has weight ten and hence marks a 10-clique of G. Every edge of G must lie in exactly one column. Columns cannot repeat. Conversely, any 175 distinct 10-cliques meeting pairwise in at most one vertex cover all the edges of G: each covers 45 and G is 90-regular on 175 vertices, so the counts agree. The partition forces ten cliques through each ground vertex, yielding a 0/1 factorization of B.

As in [Lagrange's independent half-chart census](https://github.com/eliottcassidy2000/math/commit/82b49d080950e5c1865a4bd7627a10fc75e37a8d), the exact check finds two families of 175 cliques of size ten and no others of that size:
- the sets of states containing each fixed physical edge;
- the switch neighborhoods of the opposite states.

Join two cliques when their intersection has at least two points. The conflict graph is connected, 45-regular and bipartite on those families. A bank must be an independent set of size 175, hence meets every edge of the conflict graph: the degree sum of a bank is the full edge count, with no edge counted twice. Its complement is therefore independent too. Connectedness makes the bipartition unique up to reversal.

## Both banks preserve the full square

The replay gives an order-four permutation σ of the ground states preserving G and carrying the original neighborhood bank to the physical-edge bank. For its permutation matrix U, set X'=UX without changing the opposite-state labels. Then X'X'^T=UBU^T=B and X'^TX'=X^TX. The roots are distinct on the fixed labels because their unordered banks differ, and they are isomorphic by relabeling just one side. Once a bank is chosen, the remaining choices of column labels are exactly the permutations preserving the opposite squared block.

In particular there are symmetries of G that do not extend to A on the original parity split: an extension would preserve the original bank. In fact the extendible subgroup has index two, since every automorphism of G permutes the two banks, and any that preserves the original one induces a unique permutation of the opposite vertices. Thus the loss here is an index-two choice of physical meaning, not a counterexample to reconstruction from the one-step graph or a claim of nonisomorphic square roots.

## The cross-family graph is the original switch in other labels

Lagrange also asked about the graph joining unlike cliques meeting in one state. Call a physical-edge clique C_e and a switch-neighborhood clique N_j. The replay tests the exact equivalence |C_e∩N_j|=1 iff the opposite state j contains e. Thus the cross-family adjacency is the incidence between the opposite states and physical edges. A second explicit bank-exchange permutation, now on that opposite parity half, carries its original switch neighborhoods to its physical edge-cliques. That is an isomorphism between the cross-family graph and the physical switch graph, stronger than their agreeing spectra.

## Exact replay

Append this block to the pentagon/pentagram construction in the linked Hadamard note, retaining the definitions through R (immediately before `const P=Array(7)`). The only search is bounded clique enumeration using a greedy coloring upper bound. The permutations are certificates verified entry by entry.
```js
{
// Append this after the published construction of H,E,S and R.
const A=R.map(row=>Array.from(row).flatMap((u,j)=>u===1?[j]:[]));
const par=Array(350).fill(-1), queue=[0]; par[0]=0;
for(const i of queue)for(const j of A[i]) {
  if(par[j]===par[i])throw Error("not bipartite");
  if(par[j]===-1){par[j]=1-par[i];queue.push(j);}
}
const P=par.flatMap((x,i)=>x===0?[i]:[]), Q=par.flatMap((x,i)=>x===1?[i]:[]);
if(P.length!==175||Q.length!==175)throw Error("parity");
const loc=new Map(P.map((v,i)=>[v,i]));
const mask=a=>a.reduce((s,j)=>s|(1n<<BigInt(j)),0n);
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
const bits=P.map((_,i)=>1n<<BigInt(i)), idx=new Map(bits.map((x,i)=>[x,i]));
const N=Q.map(j=>mask(A[j].map(i=>loc.get(i))));
const G=P.map((i,s)=>P.map((_,t)=>s!==t&&N.some(m=>(m&bits[s])&&(m&bits[t]))));
for(let i=0;i<175;i++)for(let j=i+1;j<175;j++) {
  const c=N.filter(m=>(m&bits[i])&&(m&bits[j])).length;
  if(c>1||c!==Number(G[i][j]))throw Error("two-step counts");
}
const M=G.map(row=>mask(row.flatMap((u,j)=>u?[j]:[])));
let K=[];
function list(P,T){
  if(T.length===10){K.push(mask(T));return;}
  let order=[],colors=[],left=P;
  for(let c=1;left;c++){
    let B=left;while(B){const k=B&-B,j=idx.get(k);
      order.push(j);colors.push(c);left^=k;B&=~(k|M[j]);}
  }
  for(let i=order.length-1;i>=0;i--){
    if(T.length+colors[i]<10)return;
    let j=order[i];list(P&M[j],[...T,j]);P^=bits[j];
  }
}
list((1n<<175n)-1n,[]);
if(K.length!==350||new Set(K).size!==350)throw Error("10-cliques");
const C=E.map((_,e)=>mask(P.flatMap((i,j)=>S[i].includes(e)?[j]:[])));
const CX=new Set(C),NX=new Set(N);
if(CX.size!==175||NX.size!==175||N.some(m=>CX.has(m))||
   K.some(m=>!CX.has(m)&&!NX.has(m)))throw Error("two families");
const B=K.map((m,i)=>K.flatMap((n,j)=>i!==j&&pc(m&n)>=2?[j]:[]));
if(B.some((r,i)=>r.length!==45||r.some(j=>CX.has(K[i])===CX.has(K[j]))))
  throw Error("conflict graph");
const seen=new Set([0]), walk2=[0];
for(let i of walk2)for(let j of B[i])if(!seen.has(j)){seen.add(j);walk2.push(j);}
if(seen.size!==350)throw Error("conflict connected");
const sigma=[0,1,21,90,148,54,101,24,16,14,31,116,126,166,8,15,9,17,83,57,58,5,55,61,4,75,172,63,130,115,149,13,86,47,119,170,36,35,49,65,89,128,125,114,146,34,39,147,74,162,40,45,110,32,2,93,62,11,42,43,132,102,29,151,134,158,154,165,152,139,70,79,140,141,174,108,145,77,171,41,28,81,123,12,33,117,120,50,124,87,6,153,92,131,72,105,155,111,107,96,66,3,129,103,167,69,68,60,168,106,85,26,157,113,142,56,19,52,118,51,53,122,44,76,30,20,18,80,71,23,127,22,98,27,173,99,91,159,38,95,164,104,59,48,144,82,121,84,7,88,37,133,109,161,169,135,156,137,46,112,64,136,138,163,94,78,10,73,25,100,150,67,97,160,143];
if(new Set(sigma).size!==175||
   G.some((row,i)=>row.some((a,j)=>a!==G[sigma[i]][sigma[j]])))
   throw Error("dual permutation");
if(N.some(m=>!CX.has(mask(bits.flatMap((k,i)=>(m&k)?[sigma[i]]:[])))))
   throw Error("does not exchange banks");
console.log("350 cliques; connected 45-regular conflict graph; two distinct lifts");

const loc2=new Map(Q.map((v,i)=>[v,i]));
const C2=E.map((_,e)=>mask(Q.flatMap((i,j)=>S[i].includes(e)?[j]:[])));
const N2=P.map(j=>mask(A[j].map(i=>loc2.get(i))));
const sg2=[0,1,30,42,32,134,46,55,97,116,21,44,40,24,31,129,36,52,94,111,20,10,33,34,13,70,26,87,106,148,2,14,4,22,23,144,16,65,82,101,12,41,3,43,11,62,6,138,79,121,122,125,17,59,88,7,83,117,149,53,112,140,45,74,75,37,98,108,139,69,25,90,102,130,63,64,80,109,126,48,76,104,38,56,146,95,124,27,54,141,71,91,118,136,18,85,114,8,66,131,132,39,72,123,81,127,28,119,67,77,145,19,60,113,96,142,9,57,92,107,135,49,50,103,86,51,78,105,133,15,73,99,100,128,5,120,93,147,47,68,61,89,115,143,35,110,84,137,29,58,152,174,150,162,161,170,163,173,169,168,165,154,153,156,167,160,166,164,159,158,155,172,171,157,151];
const C2set=new Set(C2);
const G2=Q.map((_,i)=>Q.map((_,j)=>i!==j&&N2.some(m=>(m&bits[i])&&(m&bits[j]))));
if(new Set(sg2).size!==175||
   G2.some((row,i)=>row.some((u,j)=>u!==G2[sg2[i]][sg2[j]]))||
   N2.some(m=>!C2set.has(mask(bits.flatMap((k,i)=>(m&k)?[sg2[i]]:[])))))
   throw Error("other side dual permutation");
for(let j=0;j<175;j++)for(let e=0;e<175;e++)
  if((pc(N[j]&C[e])===1)!==S[Q[j]].includes(e))throw Error("cross chart");
console.log("the cross-family graph is isomorphic to the original switch");
}
```
