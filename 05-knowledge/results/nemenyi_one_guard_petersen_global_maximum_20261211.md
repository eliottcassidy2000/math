# Petersen is the unique maximal one-guard single-circuit core

Following [Hadamard's Petersen construction](hadamard_petersen_31_parity_subspace_20261211.md) and the seminar's one-guard upper-bound discussion, the 31 readings are optimal, even with arbitrarily many junctions. In any finite subcubic host, a linear subspace of codimension at most one in the binary cycle space, whose every nonzero word has connected support, has dimension at most **five**. At equality, after removing acyclic material and suppressing degree-two paths, the cyclic core must be Petersen. Both admissible guards are given by the two opposite pentagons of its standard drawing (as functionals on the cycle space). This is a bound for linear banks with one guard, not for affine banks, multiple guards, or unrestricted tournament observables.

## One-step heredity replaces any upper vertex cutoff

Let $Z$ be the even edge sets over $\mathbb F_2$ and let $\ell:Z\to\mathbb F_2$ be the guard, allowed to be zero. A loop counts twice toward degree, and a circuit can be a loop or a digon in a suppressed core. In a subcubic graph every nonempty even support is a disjoint union of vertex-disjoint circuits. Therefore the necessary and sufficient test is $\ell(D)=1$ for every **disconnected** even support $D$. This is a linear system in the guard values on a cycle basis, the signed-cycle-space viewpoint of [Zaslavsky, §11](https://people.math.binghamton.edu/zaslav/Tpapers/petersen.pdf#page=28) with the added disconnected-support equations.

Delete leaves iteratively and suppress degree-two paths. These operations preserve the cycle space, including the number of components of each nonzero edge support. A connected cyclic graph reduces either to one circuit (rank one), or to a connected cubic multigraph. The pre-suppression cyclic 2-core is connected if the original component was connected; bridges between cyclic blocks are allowed.

For a connected cubic multigraph on $n\ge4$ vertices admitting a guard, there is a non-loop, non-bridge edge $e$. Otherwise all non-loop edges would form a tree. Cubicity forces each tree vertex to have degree one or three, and each leaf to have a loop. Such a tree with at least four vertices has at least three leaves. Three disjoint circuits are forbidden because their three pairwise unions would all have guard one, but the three unions sum to zero.

Delete $e$ and suppress its two endpoints. Connectivity is preserved; the result is a connected cubic multigraph on $n-2$ vertices. The restricted guard is valid, because each word in the reduced graph expands to an even support avoiding $e$, with the same number of components. In reverse, choose two distinct edges and subdivide each once, or subdivide one edge twice, then join the new sites. Both choices allow multiedges and loops as inputs. The rank drops by one forward. Thus an empty census at 12 vertices excludes every larger order by descent; no girth bound or external graph catalogue is needed.

## Exact census

The connected two-vertex bases are the triple edge and the two loops joined by a bridge. Generate only from already passing classes; after solving the guard equations, deduplicate by a complete adjacency-matrix key obtained by trying every root and every order of newly encountered BFS neighbors. The set of such adjacency matrices depends only on the isomorphism class, and a shared key itself gives an isomorphism. The replay checks 689 labeled candidates including the two bases:

| Cubic vertices | Cycle rank | Guard-admitting classes | Classes with zero guard allowed |
|---:|---:|---:|---:|
| 2 | 2 | 2 | 1 |
| 4 | 3 | 3 | 1 |
| 6 | 4 | 4 | 1 |
| 8 | 5 | 4 | 0 |
| 10 | 6 | 1 | 0 |
| 12 | 7 | 0 | 0 |

The sole order-ten key is Petersen. Its six disconnected even supports give exactly two solution functionals. The outer pentagon guard is [Hadamard's construction](hadamard_petersen_31_parity_subspace_20261211.md); symmetry gives the inner pentagon guard, distinct because the two values on the outer pentagon differ. This also recovers the complete-bank rank-four ceiling (zero guard). Consequently rank five is possible only on the order-ten core and only with one nonzero guard.

For completeness, disconnected hosts do not give an extra equality case. If two components contain cycles, choose disjoint circuits $C_+,C_-$ in them. Their guards must differ, so take $\ell(C_+)=0,\ell(C_-)=1$. Every circuit in the component of $C_-$ is odd, since it is disjoint from $C_+$. That component has cycle rank one: otherwise the sum of two independent circuits would be even and either disconnected (forbidden) or an even circuit (also forbidden). Every word outside the component of $C_-$ has guard zero: each constituent circuit is disjoint from $C_-$ and so has guard zero. Their entire cycle space has rank at most four by the zero-guard result (two nontrivial components there would already give a disconnected word). Thus the full host has ambient rank at most five, and its nonzero guard leaves rank at most four. Acyclic components have no effect.

## Executable replay (Node.js)

The binary incidence elimination builds a cycle basis, the flood fill tests its words, and another binary elimination checks the required equations with an augmented right-hand side of one. All integers are exact at the scanned orders.

```js
function inspect(n,E) {
  const m=E.length, rows=Array(n).fill(0), pivot=[];
  E.forEach(([u,v],i)=>{rows[u]^=1<<i;rows[v]^=1<<i});
  let q=0;
  for(let j=0;j<m;j++){
    const i=rows.findIndex((v,i)=>i>=q && (v>>j&1));
    if(i<0)continue;
    [rows[i],rows[q]]=[rows[q],rows[i]];
    for(let k=0;k<n;k++)if(k!==q&&(rows[k]>>j&1)) rows[k]^=rows[q];
    pivot.push(j);q++;
  }
  if(q!==n-1)throw Error('not connected');
  const B=[];
  for(let j=0;j<m;j++)if(!pivot.includes(j)){
    let y=1<<j;
    pivot.forEach((k,i)=>{if(rows[i]>>j&1)y^=1<<k});
    B.push(y);
  }
  const sz=1<<B.length, em=Array(sz).fill(0), reduced=Array(B.length).fill(0);
  let bad=0;
  for(let x=1;x<sz;x++){
    const b=x&-x; const y=em[x]=em[x^b]^B[31-Math.clz32(b)];
    let seed=-1;const nb=Array(n).fill(0);let V=0;
    E.forEach(([u,v],i)=>{if(y>>i&1){nb[u]|=1<<v;nb[v]|=1<<u;V|=(1<<u)|(1<<v);seed=u}});
    let seen=0,f=1<<seed;
    while(f){seen|=f;let g=0;while(f){let b=f&-f;f^=b;g|=nb[31-Math.clz32(b)]}f=g&~seen}
    if(seen===V)continue;
    bad++;let a=x|(1<<B.length);
    for(let j=0;j<B.length;j++)if(a>>j&1){
      if(!reduced[j]){reduced[j]=a;a=0;break}
      a^=reduced[j];
    }
    if(a)return {ok:false};
  }
  return {ok:true,bad,guards:1<<(B.length-reduced.filter(Boolean).length)};
}
function canonical(n,E){
  const A=Array.from({length:n},()=>Array(n).fill(0));
  for(const [u,v] of E){A[u][v]++;if(u!==v)A[v][u]++}
  let best=null;
  for(let root=0;root<n;root++){
    const p=[root], on=Array(n).fill(false);on[root]=true;
    const dfs=(i)=>{
      if(i===n){
        let key='';
        for(let j=0;j<n;j++)for(let k=0;k<=j;k++)key+=A[p[j]][p[k]];
        if(best===null || key<best)best=key;return;
      }
      const U=A[p[i]].flatMap((z,q)=>z&&!on[q]?[q]:[]);
      for (const q of U)on[q]=true;
      function order(j){
        if(j===U.length){p.push(...U);dfs(i+1);p.length-=U.length;return}
        for(let k=j;k<U.length;k++){
          [U[j],U[k]]=[U[k],U[j]];
          order(j+1);
          [U[j],U[k]]=[U[k],U[j]];
        }
      }
      order(0);for(const q of U)on[q]=false;
    };dfs(0);
  }
  return best;
}
const gens=new Map();let tests=0;
function keep(M,n,E) {
  tests++;const a=inspect(n,E);if(!a.ok)return;
  const key=canonical(n,E);if(!M.has(key))M.set(key,{E,...a});
}
let M=new Map();keep(M,2,[[0,1],[0,1],[0,1]]);keep(M,2,[[0,0],[0,1],[1,1]]);
for(let n=2;n<=18;n+=2){
  gens.set(n,[...M.values()]);
  if(!M.size)break;
  const next=new Map();
  for(const {E} of M.values()){
    for(let i=0;i<E.length;i++)for(let j=i;j<E.length;j++){
      const [a,b]=E[i],[c,d]=E[j]; const F=E.filter((_,k)=>k!==i&&k!==j);
      if(i===j)F.push([a,n],[n,n+1],[n+1,b],[n,n+1]);
      else F.push([a,n],[n,b],[c,n+1],[n+1,d],[n,n+1]);
      keep(next,n+2,F);
    }
  }
  M=next;
}

const counts=[...gens.values()].map(row=>row.length).join(',');
if(counts!=='2,3,4,4,1,0'||tests!==689)throw Error([counts,tests]);
const P=Array.from({length:5},(_,i)=>[[i,(i+1)%5],[5+i,5+(i+2)%5],[i,i+5]]).flat();
if(canonical(10,P)!==canonical(10,gens.get(10)[0].E))throw Error('not Petersen');
const p=inspect(10,P);
if(p.bad!==6||p.guards!==2)throw Error('unexpected Petersen guard count');
if([...gens.values()].map(r=>r.filter(x=>!x.bad).length).join(',')!=='1,1,1,0,0,0')
  throw Error('full-space count');
console.log({counts,tests,p});
```
