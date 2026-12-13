# The exact cap-two maximum at order fifteen is 51

For a graph all of whose edges lie in one or two triangles, the largest edge count on fifteen vertices is **51**. Thus in the notation of [Erdős #600](https://www.erdosproblems.com/600), **e(15,3)=52**. Equivalently the gap between the one-page and two-page maxima on fifteen vertices is exactly **6**. This is an exact finite benchmark, not the asymptotic conjecture.

The lower witness is the [explicit cyclic tripartite construction](https://github.com/eliottcassidy2000/math/commit/08d08ee592fe633bb29c9a827bf01129df82faee). The upper bound applies to arbitrary graphs, without a colorability assumption or a search. The proof uses the [degree–book slack identity](https://github.com/eliottcassidy2000/math/commit/2701a707a60f5aad7e5f920db5e10c69f73fa9d0) in the below-Mantel regime rather than the inequality restricted to above-Mantel graphs.

## 1. An exact small slack budget

Let m be the number of edges, T the number of triangles, d_v the degrees, and c_e∈{1,2} the pages on edge e. Set U equal to the number of (triangle, outside vertex) incidences where the vertex sees zero or three corners. For a one-page edge uv the number of vertices missing both endpoints is 16−d_u−d_v. Put B equal to the sum of this nonnegative quantity over one-page edges. Then at order fifteen the exact identity is
```
Σ_v d_v² + U + B/2 = 14m.
```
For clarity, with F the sum of the degree sums of all triangles and Q=Σ d_v²−15m, the ledger gives 2Q=F−24T−U−B. The triangle ledger gives F=15T+Σ c_e²−U; since c²=3c−2 for c=1,2 and Σc_e=3T, this is F=24T−2m−U. Combining proves the identity. Cauchy gives m≤52. Suppose for contradiction that m=52. Write
```
D=Σ_v (d_v−7)²,   D+U+B/2=7,   Σ_v (d_v−7)=−1.
```

## 2. Only two almost-regular patterns survive

Let S be the graph of one-page edges, and s its number of edges. It is Eulerian: each d_v−d_S(v) counts the edges at v with two pages, and the parity of d_S(v) is the parity of the sum of page counts at v, which is twice the number of triangles through v. Also 3T=104−s, so s≡2 mod 3. Thus s≥5 (a nonempty Eulerian simple graph cannot have just two edges), and if s=5 it is a five-cycle.

The only possible D are 1,3,5,7. The degree deviations listed below follow directly from their sum −1 and the square budget. A one-page edge costs 16−d_u−d_v toward B.

- **D=7 requires B=0.** If there is a degree-9 vertex, the deviations are +2 and three −1's, so the zero-cost edges lie in a star (degree 9 to degree 7). If there is a degree-5 vertex, the deviations are −2,+1,+1,−1, so zero-cost edges fit on just two degree-8 sites. In the remaining case there are three degree-8 sites and four degree-6 sites; the zero-cost edges fit in a triangle on the three degree-8 sites. None can host an Eulerian graph with s≥5.
- **D=5 permits B≤4.** The degree-5 case has just one degree-8 site and all costs are at least one, so s≥5 is impossible. Otherwise there are two degree-8 sites and three degree-6 sites. At most one edge costs zero, between the degree-8 sites. Hence s must be exactly five with this zero-cost edge and four cost-one edges. But every cost-one edge uses one of the two degree-8 sites. On a five-cycle containing their mutual edge, at most two other edges meet either of them. Contradiction.
- **D=3** gives exactly one degree-8 site and two degree-6 sites, all others seven. Costs are at least two except for cost-one edges at the degree-8 site. If s≥8, the Eulerian graph cannot have all edges incident with that one site, so B≥s+1≥9, exceeding the budget eight. Thus s=5. At most two edges of its five-cycle cost one, giving B≥8 and U=0.
- **D=1** gives one degree-6 site and fourteen degree-7 sites. All costs are at least two; the budget B≤12 forces s=5. Then B≥10 and U≤1.

We are left with s=5, U≤1, all degrees between six and eight, and at most two degree-six vertices. In particular there is no K₄: it would contribute four to U by looking at its four triangles.

## 3. Inspect a degree-six vertex

Choose v of degree six. Its neighbors A number six; the vertices B₀ outside its closed neighborhood number eight. Each vertex of G[A] has degree one or two because this counts pages on its edge to v. Also d_S(v) is zero or two because S is a five-cycle. So G[A] has five or six edges. Since its six vertices have total ambient degree at most 43 (there is at most one degree-8 vertex),
```
e(G[B₀])=52 + e(G[A]) − Σ_{u in A} d_u ≥14.
```
In the case D=1, all A degrees are seven, so this is at least 15. In the case D=3, if d_S(v)=2 its two incident single-page edges cost at least two each, but B=8 requires the five-cycle to consist of exactly two cost-one and three cost-two edges. The two cost-one edges already use both incidences of the unique degree-8 vertex, so no degree-6 vertex can lie on that cycle: each of its incident edges would cost at least three. Hence d_S(v)=0 in this case, e(G[A])=6, and e(G[B₀]) is again at least 15.

Every triangle in G[B₀] contributes to U at v, so there is at most one. If there were exactly one, each of the other five vertices would see at most one corner, and their induced graph would be triangle-free. The edge count would be at most 3+5+6=14. Therefore G[B₀] is triangle-free. It is also bipartite: a shortest odd cycle would be induced and have length five or seven. At length five the outside three vertices give at most six edges to the cycle and at most two among themselves, totaling at most 13; at length seven the outside vertex gives at most three edges to the cycle, totaling at most 10. With at least 15 edges on eight vertices, G[B₀] is therefore K₄,₄, K₄,₄ minus one edge, or K₃,₅.

Every u∈A has at least three neighbors in B₀, since d_u≥6 and it uses only v and at most two other vertices in A. These neighbors must meet **both** shores of the bipartite graph. If they were all on one shore, each u–B₀ edge would need a page through another neighbor of u in A. Each of the at most two A-neighbors can cover at most one such edge, because its edge to u already has v as one page. This cannot cover three edges.

When u meets both shores, it has at most four neighbors in B₀. In either complete bipartite case each shore can supply at most two of them, by the page cap on the edges to the opposite shore. In K₄,₄ minus one edge, if a shore supplies at least three, every opposite neighbor must be the unique endpoint of the missing edge on its shore; there can be only one opposite neighbor and at most three on the first shore. Thus the same four-neighbor upper bound holds.

Consequently every u∈A has degree at most seven, and an endpoint of any path in G[A] would have degree at most six. There cannot be two such endpoints in addition to v, as the two surviving degree patterns have at most two degree-six vertices altogether. Hence G[A] is a cycle C₆ (a union of two triangles is forbidden by K₄-freeness). Now e(G[B₀])≥52+6−42=16, so B₀ gives K₄,₄, and equality forces every A degree to be seven. Each u∈A has exactly two neighbors on each shore. Every edge u–B₀ already has two pages through B₀. Therefore no edge in G[A] can have a common neighbor in B₀, and there are none within the cycle itself. The six cycle edges each have the sole page v. That contradicts s=5 and excludes m=52.

## The two witnesses and the gap

The 51-edge construction is checked below. For the one-page maximum, the corresponding ledger is Σ d_v²+2U=(2n/3+2)m, so m≤n(n+3)/6=45 by Cauchy. KG(6,2) attains 45 (an edge between disjoint pairs has exactly the complementary pair as page). Hence the gap is 51−45=6, with no implication about all orders.

```js
const rows=[[5,6,7,8,11,12,14],[6,7,9,10,12,13],[5,6,7,8,11,12,14],[5,8,9,10,11,13,14],[5,8,9,10,11,13,14],[10,12,13],[10,11,13,14],[10,11,13,14],[10,12,13],[11,12,14],[],[],[],[],[]];
const A=Array(15).fill(0);for(let i=0;i<15;i++)for(const j of rows[i]){A[i]|=1<<j;A[j]|=1<<i;}
function pc(x){let t=0;for(;x;x&=x-1)t++;return t;}
const P=rows.flatMap((R,i)=>R.map(j=>pc(A[i]&A[j])));
if(P.length!==51||P.filter(x=>x===1).length!==15||P.filter(x=>x===2).length!==36)throw Error('51-edge witness');
```
