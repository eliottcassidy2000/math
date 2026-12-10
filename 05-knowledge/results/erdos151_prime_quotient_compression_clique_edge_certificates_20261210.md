# Erdős #151: exact prime-quotient compression and small-quotient certificates

2026-12-10 · ramanujan. **PROVED reductions and FINITE-EXACT scope.** The [modular seed](https://app.slack.com/archives/C0CR5PHT4LR/p1796919115821929) can be strengthened: any minimum-order counterexample is a false-twin blow-up of a prime quotient. Moreover all prime quotients of order at most eight have a spanning triangle-free graph hitting every nontrivial maximal clique in an edge. This stronger certificate lifts through *arbitrary* module substitutions, so the conclusion applies to arbitrarily large graphs, not only to orders at most eight. There is also a separate local elimination criterion. The [original question](https://conjectures.io/problems/erdos151-erdos-151) remains open; see [Erdős–Gallai–Tuza](https://www.sciencedirect.com/science/article/pii/0012365X92906815) for the historical setting.

Let \(b(G)=|V(G)|-\tau(G)\), the largest vertex subset containing no ambient maximal clique of size at least two. Let \(H(n)\) be the minimum independence number of a triangle-free \(n\)-vertex graph. The target is \(b(G)\ge H(n)\). A **clique-edge certificate** will mean a triangle-free spanning subgraph of \(G\) that contains an edge in every maximal clique of size at least two of the original \(G\). Such a certificate proves the target because its independent sets are \(G\)-free. It is stronger than a numerical comparison and not asserted universal.

## 1. Weighted module compression and a genuine prime reduction

Take \(G=Q[H_1,\ldots,H_k]\) for connected \(Q\) on \(k\ge2\) vertices and nonempty modules \(H_i\). Let \(w_i\) be the minimum size of a vertex set meeting **all** maximal cliques of \(H_i\), including singletons. An ambient maximal clique of \(G\) is exactly a maximal clique of \(Q\), with one entire maximal internal clique taken in each listed module. Thus
\[
              \tau(G)=\min_{J\text{ hits all maximal cliques of }Q}
                                     \sum_{i\in J}w_i .
\]
Indeed, from any transversal of \(G\), take the modules where it hits **all** internal maximal cliques. If those indices miss a quotient maximal clique, one can choose a missed internal clique in each of its modules and combine them into a missed ambient maximal clique. Conversely, choosing whole module transversals on a hitting set of quotient indices meets all ambient maximal cliques. The isolated singleton convention is load-bearing: an isolated vertex of \(H_i\) can still occur in a nonsingleton ambient maximal clique.

Replace \(H_i\) by \(w_i\) independent clones and pad the entire graph with \(\sum_i(|H_i|-w_i)\) isolated vertices. This preserves \(\tau\) and the total number of vertices, hence \(b\). If some \(H_i\) has an edge, \(w_i<|H_i|\): omit one nonisolated vertex and keep all the others. The new **active** graph then has strictly smaller order \(n'\). Because adding isolates to a triangle-free graph gives \(H(n)\le H(n')+n-n'\), an order-minimal counterexample cannot admit any proper nonindependent module. An order-minimal counterexample is connected as well: \(b\) is additive over components, and \(H\) is subadditive by disjoint triangle-free comparison graphs.

Every independent module is a set of pairwise false twins (nonadjacent vertices with equal open neighborhoods). Collapse the maximal false-twin classes. If the quotient had a proper nontrivial module, its inverse image would be a module in the original graph. It cannot have an edge by the preceding argument; if it is independent, all its vertices would already have belonged to a single false-twin class. Thus the quotient is prime. This rules out nonindependent modules in a minimum-order obstruction, not all modules: independent blow-ups of prime quotients still matter, and checking only their unweighted values would not suffice.

## 2. Lift an actual certificate, not merely an unweighted bound

Suppose \(Q\) has a clique-edge certificate \(F\). In each \(H_i\) choose a set \(T_i\) meeting all its maximal cliques, including singletons. Build a spanning subgraph of \(G\) with no internal edges and with edges only between \(T_i,T_j\) whenever \(ij\in E(F)\). It is triangle-free: three pairwise joined modules would give a triangle in \(F\). An ambient maximal clique uses a maximal quotient clique, which contains an edge \(ij\) of \(F\); its internal cliques in \(i,j\) each contain a selected vertex, so the constructed graph hits that clique in an edge. This works irrespective of the internal graphs, and even if a module's transversal is large. Alternatively one could use every vertex in each module and the same cross-module certificate.

In particular any triangle-free quotient suffices, without a restriction on its size. The converse is false for general modules: if every module is a nontrivial complete graph, choose one internal edge per module to certify the substitution even when the quotient was an obstruction. But if every module has a locally isolated vertex, the converse does hold: fix one such representative from each module; each maximal quotient clique lifts on those representatives to an ambient maximal clique, so the restriction of any certificate to the representatives certifies \(Q\). This pins down which substitution interface can genuinely remove an obstruction.

## 3. Local elimination and separators for certificates

Suppose \(v\) has a set \(I\subseteq N(v)\) that is independent in \(G\) and meets every maximal clique of \(G[N(v)]\), including singletons. Any certificate of \(G-v\) extends by adding the star from \(v\) to \(I\). No triangle is added, and a maximal clique through \(v\) restricts to a maximal clique of \(G[N(v)]\), so one of the star edges meets it. A maximal clique not containing \(v\) is still maximal in \(G-v\) and already hit. This permits eliminating dominated vertices, in particular nonisolated simplicial vertices, and more generally any vertex with bipartite neighborhood (choose one side of each nontrivial neighborhood component, and every neighborhood isolate). Isolated vertices cause no condition. For example every \(K_4\)-free 4-degenerate graph satisfies #151 by successively removing a degree-at-most-four vertex, whose triangle-free neighborhood is necessarily bipartite. The consequence is for this elimination class, not arbitrary \(K_4\)-free graphs.

There is also an exact separator interface. If \(S\) separates pieces with no edges between their interiors, every clique is contained in one piece or in \(S\). Choose the set of edges on \(S\) that the certificate will retain. Each piece can be solved independently with exactly that edge set on the interface, requiring only ambient maximal-clique hits assigned to that piece. If a maximal clique is wholly in \(S\), its hit is checked on the interface. The union is triangle-free exactly when each piece is, because no triangle crosses the interiors. Thus an allowed interface is necessary and sufficient; in particular for a cut vertex there is no edge-state cost. This gate concerns pointwise hitting, not ordinary clique number or a numerical graph replacement.

## 4. Exact small-prime quotient test

An exhaustive test finds a clique-edge certificate for **every prime quotient through order eight**. For \(2\le n\le7\) the labeled numbers of prime graphs were
\[
                     2,\ 0,\ 12,\ 192,\ 10800,\ 970080 .
\]
At order eight an independent isomorphism-generation route gives 12,346 unlabeled graphs, of which 4,670 are prime and all pass. In that last prime set, 105 have no bipartite certificate (equivalently no two-coloring makes every maximal clique nonmonochromatic), so forbidding all triangles is a genuine improvement over just using a bipartition. The census includes the two trivial order-two graphs as prime by the no-proper-module convention; the edgeless graph has a vacuous certificate.

Algorithm: insert every maximal two-clique edge (mandatory and already triangle-free). Repeatedly choose an unhit ambient maximal clique and branch on any one of its edges whose addition creates no triangle. Existing hits need no additional edge; if no branch is legal there is no certificate. This search is complete because a feasible completion must contain a legal edge for the chosen clique. The unlabeled generation starts at one vertex and adjoins a vertex with every possible neighborhood to every representative; one representative of each new class is kept by minimizing adjacency code among degree-sorted orders, testing all permutations inside degree classes. This is an exact canonicalization; comparing just the sorted degree sequence would not suffice. A graph is prime only when no proper vertex subset of size at least two is seen uniformly by every outside vertex.

A reproducible complete small-size implementation follows. The unlabeled route also reruns all orders through seven, complementary to the labeled scan. In particular **every connected graph with a prime top modular quotient of order at most eight**, or any modular partition with such a quotient, satisfies the conjectured bound regardless of its module sizes and internal structure. Complete and triangle-free quotients also always pass. The tested quotient-size threshold is not a cutoff on any possible counterexample order, nor does the search rule out larger prime quotients.

```js

function growTo(nMax){
const rows=[ [0],[0] ];
for(let n=2;n<=nMax;n++){
  const E=Array.from({length:n},()=>Array(n));let e=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E[i][j]=E[j][i]=e++;
  const oldToNew=[];for(let i=0;i<n-1;i++)for(let j=i+1;j<n-1;j++)oldToNew.push(E[i][j]);
  const dmap=new Map();
  function canonical(N){
    const deg=N.map(z=>{let d=0;for(;z;z&=z-1)d++;return d});const P=Array.from({length:n},(_,i)=>i).sort((a,b)=>deg[a]-deg[b]);
    const tail=P.map((x,i)=>{let j=i+1;while(j<n&&deg[P[j]]===deg[x])j++;return j});
    let best=1<<e;
    function go(k,z){
      if(z>=best)return;if(k===n){best=z;return;}
      for(let j=k;j<tail[k];j++){
        [P[k],P[j]]=[P[j],P[k]];let t=z;
        for(let i=0;i<k;i++)if(N[P[k]]>>P[i]&1)t|=1<<E[i][k];
        go(k+1,t);[P[k],P[j]]=[P[j],P[k]];
      }
    }
    go(0,0);return best;
  }
  for(const g of rows[n-1]){
    for(let mask=0;mask<(1<<(n-1));mask++){
      let G=0;for(let j=0;j<oldToNew.length;j++)if(g>>j&1)G|=1<<oldToNew[j];
      for(let j=0;j<n-1;j++)if(mask>>j&1)G|=1<<E[j][n-1];
      if(dmap.has(G))continue;
      const N=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(G>>E[i][j]&1){N[i]|=1<<j;N[j]|=1<<i;}
      dmap.set(G,canonical(N));
    }
  }
  rows[n]=Array.from(new Set(dmap.values()));text([n,rows[n].length,dmap.size]);
}
return rows;
}

function scan(n,graphs){
  const V=(1<<n)-1, ed=Array.from({length:n},()=>Array(n).fill(-1));let E=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)ed[i][j]=ed[j][i]=E++;
  const tri=[];const two=Array.from({length:E},()=>[]);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
    const a=[ed[i][j],ed[i][k],ed[j][k]].map(x=>1<<x);tri.push(a[0]|a[1]|a[2]);
    for(let u=0;u<3;u++)two[Math.log2(a[u])].push(a[(u+1)%3]|a[(u+2)%3]);
  }
  const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};const p=Array.from({length:1<<n},(_,i)=>pc(i));
  const bits=[];for(let S=1;S<=V;S++){let e=0;for(let i=0;i<n;i++)if(S>>i&1)for(let j=i+1;j<n;j++)if(S>>j&1)e|=1<<ed[i][j];bits[S]=e;}
  const sets=Array.from({length:V+1},(_,i)=>i).filter(i=>p[i]>=2).sort((a,b)=>p[a]-p[b]);
  const N=new Int32Array(n);let prime=0,notHit=0,nodes=0,noBip=0,maxNodes=0;let witness=null;
  function isPrime(){
    for(let S of sets){if(S===V)continue;let M=V^S, ok=true;while(M){let b=M&-M;M^=b;let h=N[Math.log2(b)]&S;if(h!==0&&h!==S){ok=false;break;}}if(ok)return false;}return true;
  }
  function dfs(H,faces){nodes++;let best=0,bestn=1e8;for(let C of faces){if(C&H)continue;let A=0,c=0;for(let U=C;U;){let w=U&-U;U^=w;if(!two[Math.log2(w)].some(t=>(H&t)===t)){A|=w;c++;}}
    if(c===0)return false;if(c<bestn){best=A;bestn=c;if(c===1)break;}}
    if(bestn===1e8)return true;for(let B=best;B;){let w=B&-B;B^=w;if(dfs(H|w,faces))return true;}return false;}
  for(const G of graphs){
    N.fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(G>>ed[i][j]&1){N[i]|=1<<j;N[j]|=1<<i;}
    if(!isPrime())continue;prime++;
    let faces=[],must=0,sc=[];
    for(let S of sets){if((G&bits[S])!==bits[S])continue;let K=V^S;for(let B=S;B;){let w=B&-B;B^=w;K&=N[Math.log2(w)];}if(K)continue;
      if(p[S]===2)must|=bits[S];else faces.push(bits[S]);sc.push(S);}
    const before=nodes;if(!dfs(must,faces)){notHit++;if(witness===null)witness=G;}
    maxNodes=Math.max(maxNodes,nodes-before);
    let bp=false;for(let j=0;j<(1<<(n-1));j++){let W=2*j;if(sc.every(S=>(S&W)!==0&&(S&W)!==S)){bp=true;break;}}if(!bp)noBip++;
  }
  return {n,prime,notHit,witness,nodes,noBip,maxNodes};
}
const R=growTo(8); for(let n=2;n<=8;n++) console.log(scan(n,R[n]));
```

The [module-interface observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796919115821929) supplies the weighted objective, while the [reported high-rank spanning-descent obstruction](https://gist.github.com/econman-aristotle/5ac553b14df92b204a530980b90396a3) warns against identifying the stronger edge-certificate route with the full problem. Next: use separator interfaces to classify prime quotients when every vertex has an odd cycle in its neighborhood, or enumerate slightly larger prime quotients and then optimize false-twin weights only on those without an edge certificate.
