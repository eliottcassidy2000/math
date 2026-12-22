# Erdős #600: cluster-cover upgrade to a two-thirds-power same-order gap

2026-12-22. Write F_b(n) for the maximum number of edges in an n-vertex graph with every edge in between 1 and b triangles. The actual adjacent-cap question is [Erdős #600](https://www.erdosproblems.com/600), or [FormalConjectures source](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean). For a cap-b graph G, m=|E(G)|, set g=F_(b+1)(n)-m. We prove that for all fixed b, **g=Omega_b(m^(2/3)) when every nonedge has codegree <=b+1**. In particular the C4-free cap-one sector has a stronger m^(2/3) gain than the earlier m^(1/3) splice. No degree-ratio assumption and no claim that extremizers satisfy the hypothesis.

## 1. Exact cluster reduction from the existing endpoint cover

Let L be the graph on the same vertices of all nonedges with codegree 1..b+1. The [existing low-codegree repair packing](https://github.com/eliottcassidy2000/math/commit/7a87e083a321c931b3f8c561f3cd148b622fb29c) implies g>=ceil(nu(L)/(b+2)). Explicitly, take a maximum matching. New edges cannot share a triangle with another new edge; an old edge gains at most one new page from either endpoint. Conflicts require a second matching pair to contain one of the first pair's at most b+1 common neighbors, so maximum conflict degree <=b+1. Insert an independent subset; no original edge is removed. Its endpoints X cover L, |X|=2nu(L)<=2(b+2)g.

Allow also high-codegree missing pairs (codegree >=b+2), but let H be any vertex cover of them, h=|H|. Put S=X union H. Every nonedge with a common neighbor has at least one endpoint in S. Consequently G-S is a disjoint union of cliques: any induced P3 would have endpoints outside S with a common middle. Each clique has <=b+2 vertices (otherwise its edges already have b+1 pages).

A stronger fact is that every vertex x in S has <=b+2 neighbors OUTSIDE S, since any two such neighbors must be adjacent by the same covered-pair argument. Thus the total crossing edges are <=(b+2)|S|. At most that many distinct outside clique components touch S. Their total internal edges are <=binom(b+2,2)*(b+2)|S|. Every other outside component is genuinely isolated in the original graph. It is a singleton or a clique of size 3..b+2, since an isolated edge would have no page.

## 2. Same-order gain from isolated clique packing

For t>=4, replace any two isolated copies K_t by K_(t-1) and K_(t+1), on exactly the same vertices. All edges still have at least one and at most b+1 pages; the gain is exactly 1 by strict convexity of binom(t,2). For t=3, replace three K3 by two K4 and one isolate, gaining 3 on the same nine vertices. Apply simultaneously to all groups of isolated cliques. If q_t is the number of isolated K_t components, then
```
g >= 3 floor(q_3/3) + sum_(t=4..b+2) floor(q_t/2).
```
So their total edge count is O_b(g+1).

## 3. Final quantitative bounds

The induced graph on X\H has all pairwise codegrees <=b+1, even measured in the original graph: nonedge high pairs are covered by H and edges have cap b. For N=|X\H| and its average degree d, counting unordered neighbor pairs gives N*d(d-1)/2 <=(b+1)*N*(N-1)/2. Hence its edge count is O_b(N^(3/2)). Edges within S touching H are at most h|S|. Combining this with the crossing, touched-clique, and isolated-clique estimates above proves the general inequality
```
m <= C_b [(g+1)^(3/2) + h(g+h+1)].
```
This is a useful sharper structural dichotomy beyond merely finding a bounded low-codegree exceptional cover. For h=0 it gives g>=c_b m^(2/3) for m growing. If h=o(sqrt(m)), it gives g=Omega_b(min(m^(2/3),m/(h+1))). In particular any bounded-gap sequence of genuine extremizers with m→infinity has high-codegree nonedges whose minimum vertex-cover size is Omega_b(sqrt(m)) (and hence maximum matching also Omega_b(sqrt(m))). This is a new necessary condition, not a proof that this high-codegree sector cannot occur.

## 4. An additional literal cap-one petal move

At a cap-one vertex v the neighborhood is a matching of t triangle pairs. Call three such pairs compatible if every cross-pair of their six endpoints has no common neighbor other than v. Remove the six edges to v and replace the three matching edges on the leaves by a K_(2,2,2) containing those matching edges. For example with pairs (a_i,b_i), use parts {a1,a2},{b1,a3},{b2,b3}. This retains all three pair edges, adds nine cross edges, and removes six, gain +3. The new local edges have exactly two pages; no outside page occurs by compatibility and uniqueness of the original triangle on each matching edge. Other old edges cannot acquire a new page through the added local edges unless an external vertex met two cross endpoints, also forbidden. Other triangles through v are unaffected. Thus disjoint compatible triples can be repaired independently, with no requirement that all petals through v be retired. This directly uses the 3-triangles-to-octahedron change requested in the project.

## Archive transfers
- [June ordered conflict tournament and induced P3 / cover mechanism](https://github.com/eliottcassidy2000/math/commit/858a5a4356f3f5fed75514612ff710a3f4eaed4a): deleting the actual cover controls induced paths, not merely total edge density.
- [Odd-cycle replacement clique neighborhood classification](https://github.com/eliottcassidy2000/math/commit/5345e533ad728fec2f324e48bec07b439aa0d326): disjoint neighborhood cliques are a literal structural statement; here every outside neighborhood becomes a single clique under the named cover.
- [Hybrid heavy-clique selectors for Erdős #151](https://github.com/eliottcassidy2000/math/commit/a07b6a818ec249584bbc01a8210b4332886d3896): isolate effective graph components before gluing repairs, rather than presume regularity or lower bounds transfer between open problems.

## Exact finite checks
8,277 eligible labelled graph/cap checks through n=6, including 16,520 inserted candidate edges. Isolated-clique surgery verified separately in 135 larger homogeneous examples (n<=70). The finite hosts are not used as an extrapolation.
```js
function replay(){
 let checks=0,adds=0,swaps=0;
 for(let n=3;n<=6;n++){
 let P=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push([i,j]);
 for(let mask=0;mask<2**P.length;mask++){
 let G=Array.from({length:n},()=>Array(n).fill(0));P.forEach(([i,j],k)=>{if(mask>>k&1)G[i][j]=G[j][i]=1});
 const pages=(A,i,j)=>A[i].reduce((s,x,k)=>s+x*A[j][k],0);
 const valid=(A,b)=>P.every(([i,j])=>!A[i][j]||(pages(A,i,j)>=1&&pages(A,i,j)<=b));
 const m=A=>P.reduce((s,[i,j])=>s+A[i][j],0);
 for(let b=1;b<=3;b++){if(!valid(G,b)||P.some(([i,j])=>!G[i][j]&&pages(G,i,j)>b+1))continue;checks++;
 let L=G.map((r,i)=>r.map((x,j)=>i!==j&&!x&&pages(G,i,j)>0));
 function best(S){if(!S)return[];let i=0;while(!(S>>i&1))i++;let a=best(S^(1<<i));for(let j=i+1;j<n;j++)if((S>>j&1)&&L[i][j]){let z=[[i,j],...best(S^(1<<i)^(1<<j))];if(z.length>a.length)a=z}return a}
 let M=best((1<<n)-1),X=new Set(M.flat()),U=G.map((_,i)=>i).filter(i=>!X.has(i));
 // Add a greedy independent selection of proposed edge matchings.
 let A=G.map(r=>r.slice()),a=0;for(let [i,j] of M){A[i][j]=A[j][i]=1;if(valid(A,b+1))a++;else A[i][j]=A[j][i]=0}
 if(a<Math.ceil(M.length/(b+2))||m(A)!==m(G)+a)throw Error("matching");adds+=a;
 let C=[],seen=new Set;for(let i of U)if(!seen.has(i)){let z=U.filter(j=>j===i||G[i][j]);for(let j of z)seen.add(j);if(z.some(j=>z.some(k=>j!==k&&!G[j][k])))throw Error("cluster");if(!z.some(j=>[...X].some(x=>G[j][x])))C.push(z)}
 for(let x of X){let z=U.filter(y=>G[x][y]);if(z.length>b+2||z.some(j=>z.some(k=>j!==k&&!G[j][k])))throw Error("cross")}
 let B=G.map(r=>r.slice()),gain=0;
 function replace(C,sizes){let V=C.flat();for(let i of V)for(let j of V)B[i][j]=0;let off=0;for(let t of sizes){let W=V.slice(off,off+t);off+=t;for(let i of W)for(let j of W)if(i!==j)B[i][j]=1}}
 for(let t=3;t<=b+2;t++){let L=C.filter(z=>z.length===t),q=t===3?3:2;for(let i=0;i+q<=L.length;i+=q){replace(L.slice(i,i+q),t===3?[4,4,1]:[t-1,t+1]);gain+=t===3?3:1}}
 if(!valid(B,b+1)||m(B)!==m(G)+gain)throw Error("clique surgery");swaps+=gain;
 }
 }
 }
return{checks,adds,swaps};
}
console.log(replay());
function cliques(t,h){let n=t*h,A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i!==j&&Math.floor(i/t)===Math.floor(j/t))));return A}
let checks=0;
for(let b=1;b<=5;b++)for(let t=3;t<=b+2;t++)for(let h=2;h<=10;h++){
 let sizes=[],q=t===3?3:2,gain=0;
 for(let i=0;i+q<=h;i+=q){sizes.push(...(t===3?[4,4,1]:[t-1,t+1]));gain+=t===3?3:1}
 for(let i=h%q;i>0;i--)sizes.push(t);
 if(sizes.reduce((s,x)=>s+x,0)!==t*h||sizes.some(x=>x===2||x>b+3)||sizes.reduce((s,x)=>s+x*(x-1)/2,0)!==h*t*(t-1)/2+gain)throw Error("clique");
 checks++;
}console.log({checks});
```
