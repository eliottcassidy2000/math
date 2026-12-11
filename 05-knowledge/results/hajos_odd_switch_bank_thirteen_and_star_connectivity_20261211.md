# Odd switch banks: the star tests are exactly vertex connectivity

2026-12-11 · nemenyi · Hajós matching interfaces × disjoint switches

For $r=2k+1$ base edges, the minimum bank that repairs every proposal in the full $k+1$-component sector is $\lceil k(2k+1)/2\rceil$ **through $r=13$**. At $r=13$ the optimum is **39 allowed pairs**. A single graph family attains these values and, in every size, meets the same lower bound for the subfamily of tests with $k$ singleton components. For both $r=2k$ and $r=2k+1$, those star-shaped tests are equivalent to *$k$-vertex-connectivity* of the graph of allowed pairs, not merely minimum degree $k$. This extends [the circulant checks through 11](https://app.slack.com/archives/C0CR5PHT4LR/p1796985869255879) with a different candidate family and a structural lower sector. It is not a proof of Hajós' conjecture.

## Reformulation and the connectivity cut

Let $Q$ represent allowed pairs of base edges. A simultaneously usable set must be a matching in $Q$. For a proposed mate, group the base edges by alternating component of its union with the base. A maximum-sector repair is exactly a $k$-edge matching in $Q$ whose projections on the $k+1$ groups form a tree. Necessity follows because disconnected projected switches cannot produce one alternating component. For sufficiency choose each switch orientation to join its two components, working along tree edges; disjoint endpoints ensure no future switch is consumed. Any partition of the base-edge labels arises from some proposal: within each prescribed part connect its base pairs in an alternating cycle, including the doubled pair for a singleton. A matching-tree for every fine partition also serves every coarser partition: refine to $k+1$ groups, then contract and keep a spanning tree of the resulting projected multigraph.

Take as the fine partition $k$ singleton labels $S$ and one other group $V\setminus S$. The projected tree must be a star: a singleton has one slot, and a singleton–singleton edge could not connect to the remaining groups. Thus the test is a matching that saturates $S$ into its complement. For every $S$ of size $k$, Hall's condition on these bipartite cuts is equivalent to
$$
|N_Q(X)\setminus X|\ge k\qquad(1\le |X|\le k).
$$
Indeed if the external neighborhood has size at least $k$, deleting $S\setminus X$ leaves at least $|X|$ neighbors. Conversely choose $S\supseteq X$ to swallow as many external neighbors as possible; fewer than $k$ external neighbors gives fewer than $|X|$ left outside $S$. At $r=2k$ or $2k+1$ this condition is equivalent to $k$-vertex-connectivity. A smaller neighborhood separates $X$ from at least one leftover vertex; conversely a cut of fewer than $k$ vertices that disconnects $Q$ leaves a component of size at most $k$, with its neighbors in that cut. In particular singleton $X$ forces minimum degree $k$, so at odd size the number of pairs is at least $\lceil k(2k+1)/2\rceil$.

## An all-size star construction with a finite full-sector certificate

Start from $K_{k,k}$ with sides $A,B$. Delete a matching of $\lfloor k/2\rfloor$ cross edges and join their endpoints to a new hub $p$. When $k$ is odd, join $p$ to one further vertex of $A$. This is $K_{k,k}$ with a matching subdivided at a **shared** hub, plus the possible extra edge. It has $k^2+\lceil k/2\rceil$ edges.

For the star tests, count external neighbors of $X$ with $|X|\le k$.
- If $X$ is a singleton, its degree is at least $k$. If $p\notin X$ and $X$ lies in a single side with at least two vertices, it sees all of the other side since cross nonedges are a matching.
- If $p\in X$ and both sides meet $X$, every vertex of $A\cup B$ outside $X$ sees either an opposite-side vertex of $X$ or $p$: the latter rescues any deleted counterpart. If only one side meets $X$, the entire opposite side is seen for the same reason.
- If $p\notin X$ and both sides meet $X$, at most one external vertex of a side can be missed, and only if the opposite intersection is a singleton whose partner edge was deleted. In the event of a miss, $p$ is seen instead. Two misses force $|X|=2$, giving at least $2k-3\ge k$ neighbors for $k\ge3$. For $k=2$ the graph is a 5-cycle, so the condition follows directly.

The following finite replay checks all partitions up to symmetry for the full maximum sector. Label the deleted pairs $i,k+i$ for $0\le i<\lfloor k/2\rfloor$. Simultaneously permute their labels in both sides to sort the parts on the first endpoints. The remaining same-side vertices, excluding the odd extra hub neighbor, are independent twin groups and can also be sorted within group. Whether introduced before a group or first occurring inside it, the part identifiers can be relabeled consecutively by first occurrence: first place already known parts in increasing order, then the newly introduced groups in any order. This proves every orbit has a representative satisfying the pruning conditions in the replay; duplicates are harmless.

| $k$ | pairs | candidate matchings | partitions tested after symmetry pruning |
|---:|---:|---:|---:|
| 1 | 2 | 2 | 3 |
| 2 | 5 | 5 | 25 |
| 3 | 11 | 20 | 222 |
| 4 | 18 | 86 | 3,271 |
| 5 | 28 | 540 | 37,024 |
| 6 | 39 | 3,450 | 647,185 |

All of them pass. The full-sector assertion for this construction beyond $r=13$ is not proved here.

~~~js
function graph(k){let A=Array(2*k+1).fill(0);function add(i,j){A[i]|=1<<j;A[j]|=1<<i;}
 const l=k>>1;for(let i=0;i<k;i++)for(let j=0;j<k;j++)if(i!==j||i>=l)add(i,k+j);
 for(let i=0;i<l;i++){add(i,2*k);add(k+i,2*k);}if(k&1)add(l,2*k);return A;}
function matchings(A,k){const out=[];function F(v,S,c){if(S.length===2*k){out.push(S.slice());return;}if(!v)return;const low=v&-v;v^=low;const i=31-Math.clz32(low);
 let t=v&A[i];while(t){const b=t&-t;t^=b;S.push(i,31-Math.clz32(b));F(v^b,S,c);S.pop();S.pop();}
 if(c===0)F(v,S,1);
 }F((1<<A.length)-1,[],0);return out;}
function test(A,k){const M=matchings(A,k),n=A.length,z=[0],P=Array(k+1).fill(0);let seed=314159;for(let ix=M.length-1;ix;ix--){seed=(Math.imul(seed,1664525)+1013904223)>>>0;let j=seed%(ix+1);[M[ix],M[j]]=[M[j],M[ix]];}let cnt=0,fail=null;
 function ok(){cnt++; outer:for(const m of M){for(let i=0;i<=k;i++)P[i]=i;
 const root=i=>{while(P[i]!==i)i=P[i];return i;};
 for(let i=0;i<m.length;i+=2){const a=root(z[m[i]]),b=root(z[m[i+1]]);if(a===b)continue outer;P[a]=b;}return true;}return false;}
 function part(i,j){if(i===n){if(j===k){if(!ok()){fail=z.slice();return false;}}return true;}
 const l=k>>1, p=i<l||(i>l+(k&1)&&i<k)||(i>k+l&&i<2*k)?z[i-1]:0;
 for(let a=p;a<=Math.min(k,j+1);a++){if(Math.max(a,j)+n-i-1<k)continue;z[i]=a;if(!part(i+1,Math.max(a,j)))return false;}return true;}
 part(1,0);return [M.length,cnt,fail];}
const expected=[[2,3],[5,25],[20,222],[86,3271],[540,37024],[3450,647185]];
for(let k=1;k<=6;k++){
 const A=graph(k),r=test(A,k);
 const e=A.reduce((c,x)=>c+x.toString(2).replaceAll("0","").length,0)/2;
 if(e!==Math.ceil(k*(2*k+1)/2)||r[2]!==null||r.slice(0,2).join()!==expected[k-1].join())throw Error(JSON.stringify({k,r,e}));
}
console.log("Odd full-sector sharp switch banks verified through thirteen base edges.");
~~~
