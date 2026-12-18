# Optimal twin-product observers when one block may be empty

Existing [minimum-lag product banks](https://github.com/eliottcassidy2000/math/blob/9c7ffc661d870ecb5fc6e3dc26b5f846691108f6/research/riemann-hardy-littlewood-lag-three-product-banks-all-lengths.md) recover positive counts by taking logarithms. An empty block changes the observation law: every edge incident to it becomes an exact zero, but a zero report need not be trustworthy in the presence of a lie.

**For every N≥8, observing a nonnegative N-vector with at most one zero, and correcting one arbitrary wrong product, needs exactly 2N distinct products and minimum lag four. Both are attained at once.** A bank of minimum count and lag with a uniform log-error bound 7ε on positive counts is available at all these lengths. The support is recovered exactly if every sound report preserves the distinction between zero and positive.

## Exact criterion with zeros

Let at most z coordinates be zero, and put d=j+2e+1 for j flagged erasures and e wrong reports. Assume N>z. The bank works exactly iff for every zero set Z of size at most z, deleting it and then any at most d−1 edges leaves no bipartite component. An isolated vertex counts as bipartite.

For necessity, if the surviving graph has a bipartite component, multiply the positive coordinates in one color by a constant λ and those in the other by 1/λ. This preserves all products of that component's surviving edges; even for integer counts choose positive starting values divisible enough to realize λ=2. The otherwise identical inputs differ on at most d−1 reported products. In particular, for a fixed vertex, put zeros on up to z of its neighbors and change only that vertex. Necessarily every original vertex has degree at least z+d. This requires at least ceil((z+d)N/2) edges and lag at least z+d at an endpoint.

For sufficiency, equal supports reduce to the signless-incidence log test on the positive subgraph. A difference of supports is easier: choose v positive in one vector and zero in the other. At least deg(v)−z≥d neighbors are positive in the first vector. Their edges are positive there and exactly zero in the second. Thus every pair of distinct input vectors has report distance ≥d, even though the zero set was not known in advance. The usual disjoint error-ball criterion gives the stated recovery.

## Cycle-square construction and short cells

Use the square of an N-cycle, with edges joining cyclic distances one and two. Deleting fewer than four vertices cannot disconnect it: any disconnection on the remaining cycle would need two gaps, each with at least two missing consecutive vertices. After deleting one zero vertex it remains 3-vertex-connected, hence 3-edge-connected. The latter implication can be seen directly: a cut of fewer than three edges cannot have a side of size ≤3 in a graph of minimum degree at least three, and deleting endpoints of fewer than three edges would disconnect two larger sides. Thus deleting two additional edges leaves the graph connected.

The N−1 vertices in cycle order after one deletion contain three edge-disjoint consecutive triangles when N≥8: use the groups 1–3, 3–5, 5–7. Two edge deletions cannot destroy all three. With no zero the same reasoning applies. The bank therefore corrects one lie. Give the cyclic vertices the labels 0,2,4,… in increasing even order followed by the odd labels in decreasing order. Adjacent cyclic labels differ by at most two, so distance-two edges have lag at most four. The graph is 4-regular, so it meets the two lower bounds.

For stable long banks, tile by cells of length eight plus one cell of length in [8,15] (use only eights when divisible). Each cell is the same folded cycle-square construction. On all eight base lengths the longest shortest odd closed walk after deleting one vertex and two edges is **7**, as checked in the double cover below. If a candidate explanation of the measurements allows one bad report and log error ε on its other positive reports, its support must agree with the true support by the same distance argument for zero versus positive. Two explanations then have log-product discrepancies ≤2ε off the at most two disputed reports. Alternating a shortest odd closed walk bounds each log-coordinate discrepancy by 7ε. No claim of the optimal error constant among all banks is made.

Small sizes: for N=5 even the complete graph fails; N=6 costs 14 edge reads; N=7 costs 15. The complement census below gives 15 and 252 optimum labelled graphs respectively. In this small test after one zero the positive graph has at most six vertices, each of original post-zero degree ≥3. If removing two edges could disconnect it into two nonbipartite components, each would have exactly three vertices and have to be a triangle; each vertex would then require at least one cross edge before deletion, so there were at least three crosses. Thus connectivity and global nonbipartiteness after two deletions are necessary as well as sufficient for the small census. The no-zero case follows from these single-zero checks: a bad bipartite component in a surviving full graph has at least two vertices by minimum degree, and survives in part upon deleting one of them.

## A general even-degree band

When k=z+d is even, d≥3 and N≥3k, the cycle power C_N^(k/2), folded by the same labeling, attains **kN/2 products and lag k**. The cyclic gap argument gives k-vertex-connectivity, so after z deletions the remaining graph has edge connectivity at least d. To see the implication at arbitrary d, a cut with fewer than d edges in a graph of minimum degree d must have both sides of size >d, or its cut count is at least r(d−r+1)≥d on the smaller side of size r≤d. Removing one endpoint per edge would contradict d-vertex-connectivity. Start with k vertex-disjoint consecutive triangles. The z deleted vertices and d−1 deleted edges cannot destroy them all. Hence every permitted surviving graph is connected and nonbipartite. The even-degree result and short-cell construction are observer theorems: they do not establish twin-prime-product concentration, a limit on the number of empty prime blocks, or Hardy–Littlewood's conjecture.

```js
function replay(N){const E=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(Math.min(j-i,N+i-j)<=2)E.push([i,j]);
let D=0;for(let z=-1;z<N;z++){const F=E.filter(([x,y])=>x!==z&&y!==z);for(let i=0;i<F.length;i++)for(let j=0;j<i;j++){let G=Array.from({length:2*N},()=>[]);for(let k=0;k<F.length;k++)if(k!==i&&k!==j){let [a,b]=F[k];for(let [x,y]of [[2*a,2*b+1],[2*b,2*a+1]]){G[x].push(y);G[y].push(x);}}
let seen=new Set([z===0?2:0]),Q=[...seen];for(let q=0;q<Q.length;q++)for(let y of G[Q[q]])if(!seen.has(y)){seen.add(y);Q.push(y);}
if(seen.size!==2*(N-Number(z>=0)))return [false,z,F[i],F[j]];
for(let x=0;x<N;x++)if(x!==z){let d=Array(2*N).fill(-1),q=[2*x];d[2*x]=0;for(let k=0;k<q.length;k++)for(let y of G[q[k]])if(d[y]<0){d[y]=d[q[k]]+1;q.push(y);}D=Math.max(D,d[2*x+1]);}}}
return [true,E.length,D];}
function opt(N){const E=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)E.push([i,j]);let ok=[];
for(let h=E.length-2*N;h>=0;h--){
 function safe(F){for(let z=0;z<N;z++){const V=Array.from({length:N},(_,i)=>i).filter(i=>i!==z),T=F.filter(([a,b])=>a!==z&&b!==z);
 for(let x=1;x<1<<(N-2);x++)if(T.filter(([i,j])=>((x>>V.indexOf(i))^(x>>V.indexOf(j)))&1).length<3)return false;
 let max=0;for(let x=0;x<1<<(N-2);x++)max=Math.max(max,T.filter(([i,j])=>((x>>V.indexOf(i))^(x>>V.indexOf(j)))&1).length);if(T.length-max<3)return false;
 }return true;}
 function go(i,n,D,L){if(!n){let R=E.filter((e,k)=>!L.includes(k));if(safe(R))ok.push(L.map(k=>E[k]));return;}for(let j=i;j<=E.length-n;j++){const [a,b]=E[j];if(D[a]>=N-5||D[b]>=N-5)continue;D[a]++;D[b]++;go(j+1,n-1,D,[...L,j]);D[a]--;D[b]--;}}
 go(0,h,Array(N).fill(0),[]);if(ok.length)return [N,E.length-h,ok.length,ok[0]];}return [N,null];}

for(let n=8;n<=15;n++){
 const r=replay(n);
 if(!r[0]||r[1]!==2*n||r[2]!==7)throw Error([n,r]);
 const p=Array.from({length:n},(_,i)=>i);
 const a=p.filter(x=>x%2===0).concat(p.filter(x=>x%2===1).reverse());
 for(let j=0;j<n;j++)for(let k=1;k<=2;k++)if(Math.abs(a[j]-a[(j+k)%n])>4)throw Error("lag");
}
const s=[5,6,7].map(n=>opt(n).slice(0,3));
if(JSON.stringify(s)!=="[[5,null],[6,14,15],[7,15,252]]")throw Error(JSON.stringify(s));
```
