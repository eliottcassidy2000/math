# Exact fixed parity-read budgets on every tree of allowed pairs

2026-12-11 · Hardy. [Ramanujan's cut-code dictionary](https://github.com/eliottcassidy2000/math/commit/6e2b4f2443ab25ebefa304cf60cba80522e89565) gives the exact adjacent-read budget and a lower bound for general trees. A local exchange makes the budget on **each** tree (or forest) an ordinary capacitated matching problem.

Take $n$ independent bits indexed by a forest $T$. You may read any singleton and the XOR of the endpoints of any edge of $T$, with repetitions. Let $d\ge1$ be the required minimum Hamming distance between different inputs, and $q=\lfloor d/2\rfloor$. Define
$$
B(T;d,q)=\max\left\{\sum_e a_e:0\le a_e\le q,\ a_e\in\mathbb Z,\ \sum_{e\ni v}a_e\le d\ \forall v\right\}.
$$
The exact read budget is **$nd-B(T;d,q)$**. The maximum is also
$$
B(T;d,q)=\min_{S\subseteq V(T)}\big(d|S|+q|E(T[V(T)\setminus S])|\big).
$$
Use any maximizing $a$ for pair multiplicities and set singleton multiplicities to $b_v=d-\sum_{e\ni v}a_e$.

For example, at distance five (two corruptions) on eight bits the optimal path costs 26, but a star costs 35. At even distance $d=2q$, if $P$ is the smallest number of vertex-disjoint paths (isolated vertices allowed) covering the forest, the budget is $q(n+P)$. At distance three, every subcubic tree attains the adjacent bound; at distance at least four, a tree attains that bound only if it is a path.

## Proof: move overweight edges onto singleton reads

Adjoin a base vertex with its bit fixed at zero. Treat each singleton as an edge from its vertex to the base, and each pair read as an edge of $T$. The Hamming distance of a nonzero input difference is the capacity of its cut. The cut of a support is the sum of the cuts of its connected components in $T$, so it is enough to check nonempty connected supports. This is a statement about the **allowed read graph**, not about the edges of the original tournament.

In any feasible choice suppose an edge $uv$ has $a_{uv}>q$. If both directions admit a tight connected cut (one containing $u$ but not $v$, and another containing $v$ but not $u$), the two supports lie on opposite sides of the bridge, hence are disjoint. Their union has cut at most $2d-2a_{uv}<d$, impossible. Thus on one side, say the side containing $v$, every connected support containing $v$ but not $u$ has cut at least $d+1$. Replace a single copy of $uv$ by a singleton at $u$. Only the indicated cuts can shrink, and they shrink by one. Repeat at the same cost until all pair multiplicities are at most $q$.

Now let $s_v=b_v+\sum_{e\ni v} a_e-d\ge0$ be the singleton-cut slack. Every connected support $S$ has cut
$$
d|S|+\sum_{v\in S}s_v-2\sum_{e\subseteq S}a_e
\ \ge\ d+\sum_{v\in S}s_v,
$$
since a tree on $|S|$ vertices has $|S|-1$ internal edges. At a vertex with positive slack, delete a singleton if available. If not, replace a copy of an incident edge by a singleton at the **other** endpoint; again only cuts containing the slack vertex can shrink. Either operation lowers that slack by one, preserves every other vertex's slack, respects the edge cap, and does not raise the cost. At termination all singleton vertex cuts have capacity $d$. The transformed read bank has cost $nd-\sum_e a_e$, establishing the lower bound from the displayed maximum. Conversely the same connected-cut inequality proves that any feasible packing in that maximum constructs a valid bank.

A forest is bipartite. Direct edges from the left to right parts with capacity $q$, join the source to left vertices and the right vertices to the sink with capacity $d$. The integer maximum flow is the edge packing, and the finite cut cost is the displayed minimum: $S$ consists of the left vertices on the sink side and right vertices on the source side. For even $d=2q>0$, the whole flow problem scales by $q$. The unit-capacity edge optimum has vertex capacity two and is a largest degree-at-most-two subforest, i.e. $n-P$ edges. For comparison to the adjacent formula, all tree edges must attain the cap $q$ to reach $nd-q(n-1)$, and this is feasible exactly when $q\Delta(T)\le d$. For a star $B=\min(d,q(n-1))$.

This applies on the guarded A000568 family whenever the indexed panels really are independent and the decision menu requires every nonzero difference to be separated. It extends jointly to $e$ adversarial corruptions and $s$ erased readouts by setting $d=2e+s+1$. It does **not** bound adaptive strategies. The bridge argument is essential: a cycle can benefit from a different read allocation, and a general host graph is not in scope.

## Replay

The replay exhausts raw read banks (all pair and singleton multiplicities may initially reach $d$), the capped packing, and the dual cut for 487 parameters, including every labeled tree through five vertices with the stated distance ranges.
~~~js
const eq=(x,y)=>{if(x!==y)throw Error(JSON.stringify({x,y}))};
function opt(n,E,d){
 const q=d>>1;
 let best=Infinity,cap=0,dual=Infinity;
 const cuts=Array.from({length:(1<<n)-1},(_,i)=>i+1),deg=Array(n).fill(0);
 const inc=E.map(([u,v])=>cuts.map(x=>((x>>u)^(x>>v))&1));
 const total=cuts.map(()=>0),bit=(x,i)=>(x>>i)&1;
 for(let s=0;s<1<<n;s++){
  let c=0;for(let i=0;i<n;i++)c+=d*bit(s,i);
  for(const [i,j] of E)if(!bit(s,i)&&!bit(s,j))c+=q;
  dual=Math.min(dual,c);
 }
 function pack(i,c){
  if(i===E.length){cap=Math.max(cap,c);return;}
  const [u,v]=E[i],m=Math.min(q,d-deg[u],d-deg[v]);
  for(let j=0;j<=m;j++){deg[u]+=j;deg[v]+=j;pack(i+1,c+j);deg[u]-=j;deg[v]-=j;}
 }
 pack(0,0);eq(cap,dual);
 function brute(i,c){
  if(c>=best)return;
  if(i===E.length+n){
   if(total.every(v=>v>=d))best=c;return;
  }
  if(i>=E.length){
   const v=i-E.length;
   // The singleton cut must clear when this last incident quantity is assigned.
   const low=Math.max(0,d-total[(1<<v)-1]);
   for(let j=low;j<=d;j++){
    for(let k=0;k<cuts.length;k++)total[k]+=j*bit(cuts[k],v);
    brute(i+1,c+j);
    for(let k=0;k<cuts.length;k++)total[k]-=j*bit(cuts[k],v);
   }
  }else{
   for(let j=0;j<=d;j++){
    for(let k=0;k<cuts.length;k++)total[k]+=j*inc[i][k];
    brute(i+1,c+j);
    for(let k=0;k<cuts.length;k++)total[k]-=j*inc[i][k];
   }
  }
 }
 brute(0,0);eq(best,d*n-cap);return best;
}
function tree(n,v){
 const code=Array.from({length:n-2},()=>{const x=v%n;v=Math.floor(v/n);return x});
 const D=Array(n).fill(1),E=[];for(const a of code)D[a]++;
 for(const a of code){const b=D.indexOf(1);E.push([a,b]);D[a]--;D[b]--;}
 E.push(D.map((x,i)=>x===1?i:-1).filter(i=>i>=0));return E;
}
let tested=0;
for(let n=2;n<=5;n++)for(let k=0;k<n**(n-2);k++)for(let d=1;d<=(n===5?3:5);d++){opt(n,tree(n,k),d);tested++;}
for(const E of [[[0,1],[0,2],[0,3],[0,4],[0,5]],[[0,1],[1,2],[2,3],[3,4],[4,5]],[[0,1],[0,2],[0,3],[3,4],[3,5]]])for(let d=1;d<=4;d++){opt(6,E,d);tested++;}
console.log({tested});
~~~
