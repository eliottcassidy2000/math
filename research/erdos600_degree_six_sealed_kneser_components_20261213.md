# A degree-six ball forces a sealed Kneser component

**Partial result for [Erdős #600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean).** A one-page graph is a simple graph with exactly one triangle per edge. Protect a vertex $u$ if no missing pair incident to $u$ has old codegree 1 or 2. If a vertex $v$ and its six neighbors all have degree six and are protected, its whole component is the fifteen-site graph $KG(6,2)$: vertices are the pairs of six letters, adjacent if disjoint. In fact it suffices that no positive-codegree-1-or-2 pair meets the closed neighborhood and lies wholly in the radius-three ball. This uses the *actual* zero-or-at-least-three alternative, not the [constant-codegree hypothesis](https://github.com/eliottcassidy2000/math/commit/9c8d04be2ddc7d65dc053576c680ef0e49c38a6f).

## Saturate both arms

In any one-page graph, a neighborhood induces a perfect matching. Also a vertex outside a triangle cannot see more than one corner, since seeing two would give their edge another page. Suppose $x$ sees just corner $a$ of triangle $abc$. If the pairs $xb,xc$ are protected from low positive codegree, each must have at least three common neighbors. Besides $a$, their witnesses lie in the disjoint exclusive outer neighborhoods of $b$ and $c$. Vertex $x$ must also see its unique partner in the matching on $N(a)$. That partner is in the exclusive outer neighborhood of $a$ (it is not a triangle corner). Thus $d(x)\ge6$, with equality forcing exactly three common neighbors on both pairs. In particular, if $d(x)=6$ and $y$ is at distance two, apply this at the triangle on the edge from a common neighbor to $y$. Then $x,y$ have exactly three common neighbors, provided the two required pairs pass the protection test. All vertices needed for this test are within two steps of $x$.

## Eight outer vertices in four doubled cells

Write the root neighborhood as three matched pairs. Any distance-two vertex chooses at most one per pair, because the matched pair already has its page at $v$. By saturation for the root it chooses exactly one per pair. Every root neighbor has four edges out to this second layer, so that layer has $6\cdot4/3=8$ vertices. Two root neighbors in different pairs have exactly three common neighbors, by saturation with one of them as the degree-six vertex. One is $v$ and the other two occupy the two outer cells compatible with the prescribed two bits. Thus if $z(\sigma)$ is the occupancy of three-bit cell $\sigma$, each of the twelve two-bit marginals is two. Along every cube edge the two occupancies sum to two, so the only possibilities are all eight cells of size one, or one parity of four cells all of size two.

A distance-two vertex must have exactly one matching partner through each of its three root neighbors: otherwise the edge to that root neighbor would have zero or multiple pages. To share exactly one chosen root neighbor, the partner must flip the other two bits. In the all-singleton case this forces a $K_4$ on each parity of cells, providing extra pages, a contradiction. In the doubled case it gives a perfect matching between the two copies of each pair of distinct cells, a two-lift of $K_4$. Every edge already has its page through its shared root neighbor. Therefore every base triangle must have odd switching parity. Switch sheet labels to make the three edges from a fixed base vertex negative; the three base triangles through it force the other edges to be negative as well. The outer graph is the bipartite double cover of $K_4$.

The whole labeled graph is $KG(6,2)$: label the root $01$, its six neighbors by pairs from $2345$, with disjoint pairs matched. Each of the four outer cells is named by the letter omitted by all three chosen pairs (the three pairs form a face of that four-letter tetrahedron), and its two copies have labels $0i,1i$. These have exactly the described cube edges and root-neighbor incidences. A parity switch in the three pair names identifies the selected parity with the four face signatures.

## Why it cannot have a third layer

If $t$ were at distance three, choose an adjacent outer vertex and one of that outer vertex's root neighbors $w$. Then $t,w$ have a common neighbor. All common neighbors lie among the four outer neighbors of $w$, which are paired in its neighborhood matching. Vertex $t$ cannot see both ends of any such pair, because their old edge already has its page at $w$. Hence their codegree is at most two, contradicting protection. This is the closure step; the eight outer vertices were **not** assumed degree six.

## Consequence when the maximum degree is six

For a one-page $n$-vertex host put $g=F_3(n)-|E|$, where $F_3$ permits one or two triangles per edge. The [endpoint cover](https://github.com/eliottcassidy2000/math/commit/d0e43de4620c889ce7f917c2479e98a921848d73) uses at most $6g$ vertices $X$ to meet every codegree-one or two missing pair. If $\Delta\le6$, every vertex outside the radius-three neighborhood of $X$ belongs to an isolated vertex, a triangle component, or a sealed Kneser component. To see the degree step, a nonisolated vertex in a larger component either has a distance-two vertex or is universal in that component. The second possibility gives two neighbors in different pages with codegree one, forbidden. In the first case saturation forces degree at least six, both for the root and each neighbor (all witness tests stay within radius three of the root). Apply the local theorem.

Write $s,t,p$ for the total numbers of isolated vertices, triangle components and Kneser components, respectively. Replace six isolates or two triangle components by an octahedral graph, gaining twelve or six edges, respectively. Independently apply a one-edge-gain trade in each Kneser component. In literal Kneser labels, delete $(01,23),(01,45),(23,45)$ and add $(01,02),(01,03),(02,23),(04,45)$; every final edge has one or two pages. This is the same trade lane as the [Petersen-edge marked fifteen-site benchmark](https://github.com/eliottcassidy2000/math/commit/59de03dd2d37eaa488052e0998dc8acbf9102c70), not a claim that the graph is the complement of the Petersen line graph. Therefore
```
g >= 12 floor(s/6) + 6 floor(t/2) + p,
n <= 187 (6g) + s + 3t + 15p <= 1137g + 8.
```
Here $187=1+6+30+150$ bounds the size of a degree-six radius-three ball. The linear gap bound in this low-degree class is not the main point (such hosts are sparse); the local closure removes the degree-six benchmark from a larger connected remainder unless a protected neighborhood encounters a higher-degree vertex. A general near-extremizer need not have degree at most six and need not have such clean neighborhoods.

## Replay of the local graph and trade

```js
const V=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)V.push(""+i+j);
const M=V.map(x=>V.reduce((s,y,j)=>s|([...x].every(a=>!y.includes(a))?1<<j:0),0));
const count=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
for(let i=0;i<15;i++){
 if(count(M[i])!==6)throw Error("degree");
 for(let j=i+1;j<15;j++)if(count(M[i]&M[j])!==((M[i]>>j&1)?1:3))throw Error("pages");
}
function flip(x,y){const i=V.indexOf(x),j=V.indexOf(y);M[i]^=1<<j;M[j]^=1<<i;}
for(const p of [["01","23"],["01","45"],["23","45"],["01","02"],["01","03"],["02","23"],["04","45"]])flip(...p);
if(M.reduce((s,m)=>s+count(m),0)!==92)throw Error("edge gain");
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)
 if(M[i]>>j&1 && ![1,2].includes(count(M[i]&M[j])))throw Error("trade cap");
```

## Addendum: a clean radius-two ball needs only an edge of the exception set

Let $X$ cover the missing pairs of old codegree one or two. If $B_2(v)$ avoids $X$ and the root and its immediate neighbors have degree six, the proof through the doubled parity cells uses only pairs inside $B_2(v)$. Thus the **induced** ball is $KG(6,2)$ regardless of the ambient degrees of the eight outer vertices. Every edge from the ball to its outside ends in $X$: a nonexceptional endpoint $t$ would give the same codegree-one-or-two contradiction with one of the root neighbors. This complements the concurrent [degree-six distance-three barrier](https://github.com/eliottcassidy2000/math/commit/07a6da58b129946a5a14dde4a76b2a947ba96afc), which assumes a low-degree radius-two ball and proves a complementary closure statement.

There is an additional edge-budget restriction. The unique triangle of any cross edge $ut$ ($u$ in the ball, $t$ outside) cannot have its third vertex in the ball, since the corresponding ball edge already has its page in the induced Kneser graph. Its third vertex $t'$ is another outside neighbor of $u$, hence $t'\in X$. So each attachment triangle consumes a distinct edge $tt'$ in $G[X]$, and contributes exactly two cross edges. Distinct disjoint clean balls cannot charge the same exceptional edge. For such a family, at most $|E(G[X])|$ of the balls can fail to be sealed, and their total number of attachment edges is at most $2|E(G[X])|$. In particular if the endpoint cover is independent, a clean radius-two ball already seals with no ambient degree assumptions on its second layer. This sharpens which part of the exceptional set can host the interaction; it does not force many clean balls in general.

In particular the earlier low-degree numerical corollary improves to $n\le237g+8$. Under $\Delta\le6$, take $v$ outside the radius-two expansion of $X$. If it is nonisolated and not in a triangle component, it is not universal in its component (that would give a codegree-one missing pair between its matched neighbor pairs). Some vertex at distance two then forces $d(v)=6$ by the saturation argument inside $B_2(v)$. Every root neighbor $x$ sees just $v$ in a triangle on $v$ and another neighbor pair; saturation forces $d(x)=6$ too. The induced $KG(6,2)$ already spends degree six at every site, so it seals by the maximum-degree bound, no exceptional-edge charge needed. Now $|B_2(X)|\le37|X|\le222g$; the same component trade accounting adds at most $15g+8$ vertices.
