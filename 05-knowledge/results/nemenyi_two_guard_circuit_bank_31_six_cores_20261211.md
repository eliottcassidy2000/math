# Two guard bits give six extremal cubic cores, but still only 31 single-circuit readings

A second guard does not increase the maximum number of nonzero readings in a **linear** single-circuit bank on a subcubic graph. More precisely, let $Z$ be the binary cycle space and let $W\le Z$ have codimension at most two. If every nonzero element of $W$ is supported on one circuit, then $\dim W\le5$. In the connected case there are exactly **six** 12-junction extremal reduced cores, of which four are simple. On each of these cores a genuinely rank-two guard is needed. This extends the [one-guard descent and census](nemenyi_one_guard_petersen_global_maximum_20261211.md). It is about single circuits, not the marked unions or general overlapping tournament readers.

### Descent and the additional seed

Write $W=\ker L$ for $L:Z\to\mathbb F_2^2$, allowing $L$ to have smaller rank. Removing leaves and suppressing degree-two sites preserve the cycle space and the number of components of each support. A cyclic connected host therefore reduces to one circuit or to a connected cubic multigraph (possibly with bridges, loops or multiple edges).

If four vertex-disjoint circuits existed, their span would be a coordinate four-space. The intersection of this space with $W$ would have dimension at least two. Its only permitted nonzero vectors are its four unit vectors, whereas two different unit vectors sum to a forbidden disconnected support. Thus four disjoint circuits are impossible.

In a connected cubic multigraph without a non-loop, non-bridge edge, deleting loops gives a tree with all degrees one or three. Its $n/2+1$ leaves have loops, so for $n\ge6$ it is impossible by the preceding argument. At $n=4$ this gives one additional irreducible seed, the claw whose three leaves have loops. This seed is permitted: assign one leaf-loop zero and assign the other two independent guard images. The only nonzero kernel word is the first loop. At $n=2$ both seeds are included, the triple edge and two joined loops.

Otherwise delete a non-loop, non-bridge edge and suppress its endpoints. The smaller connected cubic graph still admits a valid $L$ by restriction. Every lift of a cycle word of the smaller graph has the same number of support components, so no bad word can gain guard zero. The reverse operation subdivides two edges once each, or one edge twice, and joins the new sites. The empty 14-junction row therefore excludes larger cores regardless of girth.

### Checking the two guard coordinates

For every disconnected nonzero word with cycle-basis coordinates $x$, require $L(x)\ne0$. For each possible first guard $f$, the constraints on the second guard $g$ are exactly the linear equations $g(x)=1$ for the disconnected words with $f(x)=0$. There is no condition on $g$ if $f(x)=1$. Elimination over $\mathbb F_2$ is therefore exhaustive; it includes the one- and zero-guard cases. Deduplicate only the passing graphs by the minimum adjacency key over all breadth-first rootings and neighbor orders. Every breadth-first order is generated: process enqueued vertices in order and append all previously unqueued neighbors in every ordering.

| Junctions | Ambient rank | Cores of codimension at most two | Simple |
|---:|---:|---:|---:|
| 2 | 2 | 2 | 0 |
| 4 | 3 | 5 | 1 |
| 6 | 4 | 13 | 2 |
| 8 | 5 | 25 | 5 |
| 10 | 6 | 34 | 10 |
| 12 | 7 | 6 | 4 |
| 14 | 8 | 0 | 0 |

The six last cores have respectively 41, 27, 20, 18, 18 and 69 disconnected nonzero words, in replay order. They admit respectively 4, 8, 8, 3, 4 and 2 **distinct kernels on each fixed labeled core**, not factored by graph automorphisms. To count them, order the three nonzero dual forms in the two-dimensional row space as $f<g<f+g$ using integer masks. Test only this representative. There is no rank-one guard on these cores by the earlier one-guard result, so every such kernel has rank five. Any smaller core attaining rank five needs codimension zero or one, so only Petersen qualifies by that same result.

For a disconnected host, $W$ must be supported wholly in one connected component: nonzero words in different components would have a disconnected sum. If any unused component is cyclic, the guard budget in the used component drops by at least one. Rank five then requires a Petersen core in the used component and total cycle rank exactly one elsewhere. Acyclic parts do not affect any of these statements.

### Exact replay

The code tests 7,761 candidates before isomorphism deduplication, including the two initial seeds and the four-junction claw seed. It also prints the edge lists, cycle bases, and one guard pair for each of the six order-twelve cores. An edge mask uses the listed edge order; the two bits of each guard label are its coordinate values on the corresponding cycle-basis word.

```js
function inspect(n,E,ledger=false) {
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
  const bad=[];
  for(let x=1;x<sz;x++){
    const b=x&-x; const y=em[x]=em[x^b]^B[31-Math.clz32(b)];
    let seed=-1;const nb=Array(n).fill(0);let V=0;
    E.forEach(([u,v],i)=>{if(y>>i&1){nb[u]|=1<<v;nb[v]|=1<<u;V|=(1<<u)|(1<<v);seed=u}});
    let seen=0,f=1<<seed;
    while(f){seen|=f;let g=0;while(f){let b=f&-f;f^=b;g|=nb[31-Math.clz32(b)]}f=g&~seen}
    if(seen===V)continue;
    bad.push(x);
  }
  const parity=em;parity[0]=0;
  for(let i=1;i<sz;i++)parity[i]=1^parity[i&(i-1)];
  if(ledger){
    const good=[]; let picked=null;
    for(let f=1;f<sz;f++)for(let g=f+1;g<sz;g++){
      if(g>(f^g) || bad.some(x=>!parity[x&f]&&!parity[x&g]))continue;
      good.push([f,g]);if(!picked)picked=B.map((_,i)=>((f>>i)&1)+2*((g>>i)&1));
    }
    return {guards:good.length,picked,B,bad:bad.length};
  }
  for(let f=0;f<sz;f++){
    reduced.fill(0);let valid=true;
    for(const x of bad)if(!parity[f&x]){
      let a=x|sz;
      for(let j=0;j<B.length;j++)if(a>>j&1){
        if(!reduced[j]){reduced[j]=a;a=0;break}
        a^=reduced[j];
      }
      if(a){valid=false;break}
    }
    if(valid)return {ok:true,bad:bad.length,f};
  }
  return {ok:false};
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
for(let n=2;n<=20;n+=2){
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
  if(n===2)keep(next,4,[[0,1],[0,2],[0,3],[1,1],[2,2],[3,3]]);
  M=next;
}

const counts=[...gens.values()].map(r=>r.length).join(',');
if(counts!=='2,5,13,25,34,6,0'||tests!==7761)throw Error([counts,tests]);
const table=gens.get(12).map(({E})=>({E,...inspect(12,E,true)}));
console.log({counts,tests,table});
```
