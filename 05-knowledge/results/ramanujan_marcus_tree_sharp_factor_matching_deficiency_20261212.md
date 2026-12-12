# A matching-deficiency bound and exact dynamic program for Marcus tree blocks

In the cycle family studied by [Nemenyi](nemenyi_marcus_block_permanent_odd_cycle_occupations_20261212.md) and [Lagrange](lagrange_marcus_even_cycle_sharp_parity_factorization_20261212.md), block i contains e_i and a linear form on its two neighbors. Replace the cycle by any tree T with n>=2 vertices, allowing every vertex an arbitrary complex linear form on its neighbors (no degree-two restriction). If A is the full Gram matrix and G the matrix of block permanents, the sharp factor per(A)/per(G) is computable by a four-state tree dynamic program.

Write nu for the maximum matching size and u=n-2nu for its deficiency. The sharp factor K(T) satisfies

    K(T) >= 2^(n-nu) (3/2)^u.

Equality in this bound on K(T) holds **if and only if some maximum matching lets its unmatched vertices choose distinct matched neighbors**. Thus the sharp factor on a path is 2^(n/2) for even n and 3*2^((n-1)/2) for odd n; on an n-vertex star it is n!. Branching degree can change the factor by a factorial even at a fixed matching number. This is a restricted result for Marcus's block-permanent problem, not the unrestricted conjecture. Unlike [Euclid's choice-pseudoforest bound](euclid_marcus_pseudoforest_choice_graph_20261212.md), it permits unboundedly many options at a vertex but requires a tree of allowed undirected packets.

## Exact occupation minimum

Let f choose one neighboring vertex f(i) at every i. Define d_i=|f^(-1)(i)|, and m(f) to be the number of mutual edges f(i)=j,f(j)=i. The packet occupation type is the vector of undirected edge multiplicities, each in {0,1,2}. Its physical degree vector is 1+d_i. On a tree the degree vector recovers the packet occupation by repeated removal of leaves. The coefficient comparison follows Nemenyi's occupation identity: the full polynomial sees the factorial product of degrees, and the compressed Gram polynomial sees the factorial product of edge multiplicities. Phases are combined identically within a packet occupation and never interfere across occupations. Consequently the ratio is a weighted average of the individual ratios, and the exact best constant is

    K(T)=min_f product_i (1+d_i)! / 2^m(f).

Every minimizing assignment can be realized with pure coordinate vectors, so there is no relaxation at the minimum. At fixed coefficients with no zero columns the permanent ratio attains K(T) exactly when all nonzero packet-occupation coefficients are supported on minimizing assignments' occupations. In the tree there is actually only one assignment per possible occupation: edge multiplicities 0 and 2 leave no orientation choice, and any two orientations on the multiplicity-one edges with the same per-vertex remaining outdegree could differ only along cycles.

## Deficiency is an independent penalty

The mutual edges are a matching, so m(f)<=nu. Also the number of occupied targets (vertices of positive indegree) is at most 2nu. Indeed, choose one incoming arc per occupied target. These arcs form a matching between a source copy and a target copy of the vertices, since every source chose only one target. For a bipartite tree, this bipartite double cover splits into two copies of T. Thus the number z of zero indegrees satisfies z>=u. This step is not the same as bounding the number of mutual arcs.

For d>=1 one has (1+d)!/2^d >= (3/2)^(d-1), with equality only for d=1,2. For d=0 the ratio is one. Since sum_i d_i=n, the sum of the excesses d_i-1 over the positive-indegree targets is z. Combining these facts yields

    product_i (1+d_i)! / 2^m(f) >= 2^(n-m(f)) (3/2)^z.

Equality in the stated lower bound requires m(f)=nu, z=u, and d_i<=2 everywhere. All matched vertices are already occupied, so z=u says no unmatched vertex has any incoming edge. The remaining outgoing choices must go to matched neighbors, with at most one extra choice per matched vertex. This is exactly the distinct-neighbor condition. Conversely make the maximum matching reciprocal and use the distinct-neighbor assignment on the unmatched vertices; it attains the bound. For a star the unique center receives n-1 arcs and sends one, producing n! regardless of which leaf it chooses.

## Four-state transfer

Root the tree. At v keep two bits: p tells whether its parent chooses v, and q tells whether v chooses its parent. On each child c, the parent bit is set if v chooses c. The child's outgoing-to-parent bit contributes one to the count h of incoming child arcs at v. Merge child tables while keeping h and whether the unique outbound choice to a child has been used. Enforce exactly 1-q such choices, then charge

    2 (1+p+h)! / 2^(p q)

at v. Products and minima combine exactly. At the root take p=q=0; divide the result by 2^n to undo the one factor of two charged at each vertex. Each mutual-edge discount is paid once by its child endpoint. The total number of arithmetic operations is O(sum_v degree(v)^2), with BigInt values. Backpointers recover a pure sharp witness.

The same occupation formula and exact transfer also apply to an odd unicyclic allowed graph: strip its hanging trees, and keep the four possible directed choices on each consecutive cycle edge as the transfer boundary state. Enforce a single outgoing arc per vertex and charge each mutual pair once; maximize nothing over phases. The degree map is still injective on edge occupations by leaf stripping and the odd closing recurrence. The stronger deficiency bound above is for trees (the double-cover matching argument uses bipartiteness). This odd-cycle transfer is conceptually different from [Fermat's repeated-anchor phase transition](fermat_marcus_repeated_local_cycle_anchors_sharp_cancellation_transition_20261212.md), which changes the packet types.

## Replay

All 18,248 labeled trees on two through seven vertices, 396,849 neighbor-choice words, and paths and stars through order 30. In 16,006 labeled cases the matching-deficiency bound is attained. The replay independently minimizes over assignments and checks the dynamic program. A maximum mutual matching attains the best ratio in these small checks; the dynamic program and theorem do not assume that this is always so.

```js
const fac=n=>{let x=1n;for(let i=2;i<=n;i++)x*=BigInt(i);return x;};
const put=(a,k,x)=>{if(a[k]===undefined||x<a[k])a[k]=x;};
function tree(adj){
 function visit(v,parent){
  const child=adj[v].filter(u=>u!==parent).map(u=>visit(u,v));
  const F=Array(4);
  for(let q=0;q<2;q++){
   let b=[[1n],[]];
   for(const D of child){
    const c=[[],[]];
    for(let w=0;w<2;w++)b[w].forEach((x,h)=>{
     for(let p1=0;p1+w+q<=1;p1++)for(let q1=0;q1<=1;q1++){
      const y=D[2*p1+q1];
      if(y!==undefined)put(c[w+p1],h+q1,x*y);
     }
    });
    b=c;
   }
   for(let p=0;p<2;p++)b[1-q].forEach((x,h)=>put(F,2*p+q,x*fac(1+p+h)*(p&&q?1n:2n)));
  }
  return F;
 }
 return visit(0,-1)[0]/(1n<<BigInt(adj.length));
}
function unrank(n,key){
 const adj=Array.from({length:n},()=>[]),q=Array(n-2).fill(0),deg=Array(n).fill(1);
 const add=(i,j)=>{adj[i].push(j);adj[j].push(i);};
 for(let i=0;i<n-2;i++){q[i]=key%n;key=Math.floor(key/n);deg[q[i]]++;}
 for(const j of q){const i=deg.indexOf(1);deg[i]--;deg[j]--;add(i,j);}
 const [x,y]=deg.flatMap((d,i)=>d===1?[i]:[]);add(x,y);return adj;
}
function brute(adj){
 const n=adj.length,D=new Uint8Array(n),P=new Uint8Array(n),factors=[];
 let count=0,nu=0,best,sharp=false;
 function step(i){
  if(i<n){
   for(const j of adj[i]){P[i]=j;D[j]++;step(i+1);D[j]--;}
   return;
  }
  let m=0,x=1n;for(let k=0;k<n;k++){if(P[k]>k&&P[P[k]]===k)m++;x*=fac(1+D[k]);}
  x>>=BigInt(m);put(factors,m,x);nu=Math.max(nu,m);count++;
  if(best===undefined||x<best)best=x;
 }
 step(0);
 return {count,nu,best,factors};
}
let trees=0,choices=0,lowerEquality=0,first=null,maxDeficit=0;const ranks=[];
for(let n=2;n<=7;n++){
 let eq=0, bad=0;
 for(let i=0;i<n**(n-2);i++){
  const G=unrank(n,i),x=tree(G),v=brute(G),u=n-2*v.nu;
  if(x!==v.best)throw Error("DP");
  const bound=(1n<<BigInt(n-v.nu-u))*3n**BigInt(u);
  if(x<bound)throw Error("matching lower");
  eq+=+(x===bound);
  maxDeficit=Math.max(maxDeficit,u);
  if(x<v.factors[v.nu]){bad++;first??={n,G,ratio:String(x),maxMatching:String(v.factors[v.nu])};}
  trees++;choices+=v.count;
 }
 ranks.push([n,eq,bad]);lowerEquality+=eq;
}
for(let n=2;n<=30;n++){
 const PATH=Array.from({length:n},(_,i)=>[i-1,i+1].filter(j=>j>=0&&j<n));
 const STAR=Array.from({length:n},(_,i)=>i?[0]:Array.from({length:n-1},(_,j)=>j+1));
 if(tree(PATH)!==(n&1?3n:1n)*(1n<<BigInt(n>>1))||tree(STAR)!==fac(n))throw Error("path or star");
}
console.log({trees,choices,lowerEquality,ranks,first,maxDeficit});
```
