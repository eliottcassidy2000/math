# Two-component cycles: fast frozen-seam feasibility, hard minimum repair

**PROVED; FINITE-EXACT replay below.** This is a tractability threshold for the [comparison method](erdos151_chordal_seam_comparison_switching_hardness_erdos_20261212.md), not for unrestricted Erdős #151.

## The retained bits

Start from a graph with an orientation making every triangle cyclic. The other such orientations reverse whole components of the edge–triangle incidence graph independently: reversing only one or two arrows of a reference directed triangle cannot keep it cyclic. On the frozen seam, keep a reference arrow for red and reverse it for blue. Mark every resulting arrow by its component. An extending comparison order exists iff some choice of component flips makes this seam a directed acyclic graph. The old orientation stays attached to its physical edges; different seam edges with the same mark cannot choose separate flips.

Let Q be a designated set of q components. Suppose **every chordless seam cycle uses edges from at most two components outside Q**, without limiting the number it uses from Q. Under this explicit structural promise, comparison feasibility can be solved without listing cycles, in O(2^q(k+1)^2(n+m)) time for k components meeting the seam, n seam vertices and m seam edges.

Fix one of the 2^q choices on Q. Retain all the fixed arrows. Run topological sorting on them alone, then on their union with every single outside component in its two choices, and with every pair in its four choices. A cyclic outcome forbids that tuple of zero, one or two bits. Translate the forbidden tuples to contradictions, unit clauses or binary clauses and solve 2-SAT. Conversely, if a satisfying assignment still gives a directed cycle in the actual full seam, take a shortest one. Any chord would shorten it in one direction, so it is chordless. By the promise it is present in some tested subgraph, contradicting the assignment. Thus an assignment found under the promise extends by topological sort. Without a certificate for the promise, the same tests still give sound necessary conditions, and a candidate can be validated by one actual topological sort; failure of that candidate alone is not a refutation.

When Q is empty this simplifies further. Reversing all arcs of a tested pair preserves whether it is cyclic, so forbidden pairs have a fixed relative parity. Either both parities are forbidden or one gets a single XOR constraint. Check the resulting signed graph for consistency. If consistent, the number of successful assignments is 2 raised to the number of components of that signed graph, including isolated live bits. This counts component flips, not orders. It is the exact two-component counterpart of the rank-three boundary: four disjoint squares encoding NAE(x,y,z), NAE(x,y,¬z), NAE(x,¬y,z), NAE(¬x,y,z) have all one- and two-component projections acyclic for every bit choice, but no common solution. A single fixed component exposes all four constraints to 2-SAT.

## Optimization separates from feasibility

**Minimum frozen-edge edits for this comparison method is NP-hard even at q=0 on vertex-disjoint squares each using at most two components.** Use the physical occurrence attachments of the previous note. For each clause NAE(a,b,c), make three vertex-disjoint squares. For the pair of literals (a,b), use (a,b,b,b) on its square, and likewise for (b,c) and (c,a). At a given assignment the square is directed exactly when its pair of literal values is equal. One frozen-color flip breaks a directed square; zero suffices for any other square. Since the squares are disjoint even though their physical incoming components are linked, no seam edit can repair two squares at once. For fixed component bits, the exact distance is therefore the number of equal literal pairs. A NAE-satisfied clause contributes one and a violated clause contributes three, with repeated variables allowed. The optimal edit budget is exactly m₀+2u, where m₀ is the number of source clauses and u their minimum possible number of violations. Deciding whether the budget is at most m₀ is NAE-3SAT-hard by the reduction in the preceding note. The physical graph still has an ordinary legal extension with no edits (all AC red, all BC blue). Neither the hard optimum nor a parity contradiction refutes #151.

This is a different repair dictionary from [the stretched frozen-link clauses](nemenyi_erdos151_stretched_frozen_links_exact_repair_tails_20261212.md). Here each square is one edit site, and shared orientation bits, not spoke colors, carry the constraints. The [October ordered continuation](https://github.com/eliottcassidy2000/math/commit/f737bbe22922cd96a4312d71af4d1a9934a52c0f) archive suggests retaining precisely the comparisons that survive adjoining a piece. In this setting the topological tests give the exact comparison boundary, and the bits cannot be replaced by counts.

## Finite hostile replay

For every labeled seam on four vertices, each edge is absent or has either reference sign in any of two (then three) components. Compare the small projection algorithm with brute force. The three-component test fixes one of the components and tries both branches. These abstract support checks need no tripartite input and therefore exercise more cases than legal physical frozen seams. The final hostile fixture has a physical realization by the previous attachment construction.

```js
const R=n=>Array.from({length:n},(_,i)=>i);
const ck=(b,m)=>{if(!b)throw Error(m);};
function dag(n,E,bits){
 const M=R(n).map(()=>[]),deg=R(n).map(()=>0);
 for(const [x,y,c] of E)if(bits[c]!==-1){
  const [u,v]=bits[c]?[y,x]:[x,y];
  M[u].push(v);deg[v]++;
 }
 const Q=R(n).filter(i=>deg[i]===0);
 for(let i=0;i<Q.length;i++)for(const v of M[Q[i]])if(--deg[v]===0)Q.push(v);
 return Q.length===n;
}
function twoSAT(k,C){
 const N=2*k,G=R(N).map(()=>[]),H=R(N).map(()=>[]);
 const arc=(a,b)=>{G[a].push(b);H[b].push(a);};
 for(const [a,b] of C){arc(a^1,b);arc(b^1,a);}
 const seen=R(N).map(()=>false),Q=[],J=R(N).map(()=>-1);
 function fst(v){if(seen[v])return;seen[v]=true;for(const w of G[v])fst(w);Q.push(v);}
 function snd(v,i){if(J[v]>=0)return;J[v]=i;for(const w of H[v])snd(w,i);}
 for(const v of R(N))fst(v);
 Q.reverse().forEach((v,i)=>snd(v,i));
 if(R(k).some(i=>J[2*i]===J[2*i+1]))return null;
 return R(k).map(i=>+(J[2*i+1]>J[2*i]));
}
function branch(n,E,k,fixed){
 const b=fixed.slice(),L=R(k).filter(i=>b[i]===-1),clauses=[];
 if(!dag(n,E,b))return false;
 for(let a=0;a<L.length;a++){
  const i=L[a];
  for(let x=0;x<2;x++){b[i]=x;if(!dag(n,E,b))clauses.push([2*i+(1-x),2*i+(1-x)]);}
  b[i]=-1;
  for(let q=a+1;q<L.length;q++){
   const j=L[q];
   for(let x=0;x<2;x++)for(let y=0;y<2;y++){
    b[i]=x;b[j]=y;
    if(!dag(n,E,b))clauses.push([2*i+(1-x),2*j+(1-y)]);
   }
   b[i]=b[j]=-1;
  }
 }
 const a=twoSAT(k,clauses);
 if(!a)return false;
 for(const i of R(k))if(fixed[i]!==-1)a[i]=fixed[i];
 return dag(n,E,a)?a:null; // null means that the width promise cannot justify this branch.
}
const edges=[];for(let u=0;u<4;u++)for(let v=u+1;v<4;v++)edges.push([u,v]);
const census=[];
for(const k of [2,3]){
 let yes=0,no=0;
 const B=1+2*k;
 for(let z=0;z<B**6;z++){
  const E=[];for(let j=0;j<6;j++){
   const q=(Math.floor(z/B**j)%B)-1;
   if(q>=0){const [u,v]=edges[j],i=q>>1;E.push(q&1?[v,u,i]:[u,v,i]);}
  }
  const test=R(1<<k).some(a=>dag(4,E,R(k).map(i=>a>>i&1)));
  const found=(k===2?[[-1,-1]]:[[-1,-1,0],[-1,-1,1]]).map(f=>branch(4,E,k,f));
  ck(!found.includes(null)&&found.some(x=>x!==false)===test,"exhaustive solver agreement");
  if(test)yes++;else no++;
 }
 census.push([k,yes,no]);
}
const hostile=[];
for(const [p,s] of [[0,[0,0,0]],[1,[0,0,1]],[2,[0,1,0]],[3,[1,0,0]]]){
 for(let j=0;j<4;j++){const a=4*p+j,b=4*p+(j+1)%4,i=Math.min(j,2);hostile.push(s[i]?[a,b,i]:[b,a,i]);}
}
ck(branch(16,hostile,3,[-1,-1,-1])===null,"pair tests insufficient at width three");
ck(branch(16,hostile,3,[-1,-1,0])===false&&branch(16,hostile,3,[-1,-1,1])===false,"one fixed bit exposes the obstruction");
ck(JSON.stringify(census)==="[[2,12629,2996],[3,103411,14238]]","census");
console.log(census);
```
