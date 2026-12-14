# Erdős #600: strict same-order gain through 61

Let \(F_b(n)\) maximize edges among \(n\)-vertex graphs in which every edge is in one through \(b\) triangles. Then \(F_2(n)>F_1(n)\) for every \(4\le n\le61\). This extends the [comparison through 58](https://github.com/eliottcassidy2000/math/blob/b60c9982d15c056a148f2b9e68d5deb2aaa609cb/research/erdos600_same_order_gain_through_fifty_eight_equality_carriers_20261214.md) by comparing against *unrestricted* cap-one graphs, not only the original polar carrier. The [asymptotic Erdős problem](https://www.erdosproblems.com/600) remains open.

| order | cap-one upper bound | explicit cap-two edges |
|---:|---:|---:|
| 59 | 600 | 602 |
| 60 | 615 | 618 |
| 61 | 630 | 632 |
| 62 | 657 | 648 |

The last row is not a strict comparison. The cap-two lower bounds come from the same independent-fiber method as the [atlas triple lift](https://github.com/eliottcassidy2000/abstract-structures/blob/af1999b96cd0283b0590cc3dd30dc0f680743c42/abstract-concepts/single-page-triple-lift-local-mask-945.md), with two and three copies mixed. The new ingredient is the local budget on the cap-one side.

## A neighborhood inequality retaining the high-high edge count

Let \(G\) be cap-one with \(e\) edges and \(T=e/3\) triangles; degrees are all even. Write \(d(v)/2=10+x_v\), \(D=\sum_v x_v=e-10n\), \(C=T-190\). Let \(H=\{v:x_v>0\}\), \(h=|H|\), \(P=\sum_{v\in H}x_v\) and \(L=P-D\), the absolute negative charge.

An outside vertex cannot meet two vertices of any triangle. For a given vertex \(v\), count triangles containing \(v\), then triangles not containing \(v\) but meeting its neighborhood. These are disjoint and the latter have exactly one neighbor of \(v\). Therefore
\[
 \frac{d(v)}2+\sum_{u\sim v}\left(\frac{d(u)}2-1\right)\le T,\qquad
 \sum_{u\sim v}x_u\le C-19x_v .
\]
Summing over \(v\in H\), the positive terms count every edge in \(G[H]\) with weight at least two. The absolute negative contribution from a vertex of charge \(-a\) is at most \(a(20-2a)\le18a\), since \(a\) is a positive integer. Thus \(19P-Ch+2e(H)\le18L\).

The sum of the three degrees in any triangle is at most \(S=n+3\), or \(S=n+2\) for even \(n\) by parity. In all four rows of interest \(S\le64\). Hence no triangle contains three members of \(H\), which would have degree at least 22 each. The \(10h+P\) incidences of vertices of \(H\) with triangles force \(e(H)\ge\max(0,10h+P-T)\): an incidence beyond the first one in a triangle comes from a triangle with exactly two high vertices and accounts for an \(H\)-edge, counted once. This proves
\[
 19P-Ch+2\max(0,10h+P-T)\le18(P-D). \tag{1}
\]

## Applying the budget

For \(0\le C\le20\), use \(2\max(0,s)\ge Cs/10\) at \(s=10h+P-T\). Then (1) and \(P\ge D\) imply
\((190+C)D\le CT\), or simply \(D\le C\) because \(190+C=T\). This gives \(e\le15n-285\). The usual bound \(e\le nS/6\) makes \(C\le20\) automatic at each potentially larger multiple of three on 59 and 60 vertices.

For \(C\ge20\), use \(h\le P\) in (1) to obtain \((23-C)P+18D\le2T\). The global degree-square count is
\[
 \sum_v d(v)^2/2=200n+40D+2\sum_v x_v^2\le ST.
\]
Let \(Q=\lfloor(ST-200n-40D)/2\rfloor\); then \(D\le P\le(Q+D)/2\) since \(\sum_vx_v^2\ge P+L\). At \(n=61\), the larger multiples allowed by \(e\le nS/6\) and \(3\mid e\) are exactly \(633,636,639,642,645,648\). Inserting \(D\) as a lower bound for \(P\) when \(C\le23\), and \((Q+D)/2\) as an upper bound when \(C>23\), makes the left side exceed \(2T\) by \(38,70,96,78,85,117\), respectively. Thus \(F_1(61)\le630\).

## The boundary at 62: a small eigenspace cannot store the neighborhoods

At \(n=62\) the starting upper bound is 660 after rounding to a multiple of three. If \(e=660\), \(D=40\) and \(Q=40\), so all charges are 0 or 1, with 40 high vertices and 22 low. Each triangle has exactly two high vertices since their triangle incidence count is \(40\cdot11=2T\). The high graph \(J\) is 11-regular with 220 edges, the low vertices are independent, and every high vertex has 11 low neighbors.

Every high vertex meets every triangle that does not contain it: the local inequality is an equality, since \(T+11=11\cdot11+11\cdot10=231\). For a low vertex \(w\), let \(S_w\) be its 20 neighbors in \(J\). They induce a matching (otherwise an edge at \(w\) would have more than one page). Each high vertex outside \(S_w\) meets the high pair of every triangle through \(w\) in exactly one point. Thus its degree into \(S_w\) is 10, while a vertex in \(S_w\) has degree one into \(S_w\). For \(A\), the adjacency of \(J\), this gives \(A(\mathbf1_{S_w}-\mathbf1/2)=-9(\mathbf1_{S_w}-\mathbf1/2)\).

The eigenvalue \(-9\) has multiplicity at most three because \(\operatorname{tr} A^2=440\) already includes \(11^2\). A real affine space of dimension at most three meets the Boolean cube in at most eight points: project injectively onto a coordinate set of size equal to its dimension. But the 22 neighborhoods \(S_w\) are distinct, since identical neighborhoods would reuse the same matching edges in their page triangles. Contradiction. Hence \(F_1(62)\le657\).

## Cap-two witnesses and direct replay

Take the 27-line graph with \(a_0,\ldots,a_5,b_0,\ldots,b_5,c_{ij}\) as in the [carrier construction](https://github.com/eliottcassidy2000/math/blob/31c003e138f985af91507df6c05efdf228c4cb6c/research/erdos600-cap-one-equality-orders-and-schlafli-repair-obstruction.md), ordered with lexicographic pairs. For order 59 enlarge the five fibers \(a_0,a_1,a_2,b_3,b_4\); for order 60 add \(b_5\). For order 61 enlarge \(a_0,a_1,a_2,a_3,b_0,b_4,b_5\). Keep every other fiber at size two. In each old triangle, the masks give 12, 14, 18, 21 edges according to the number of enlarged fibers. Their local choices coexist because every base edge has a unique page. The edge formula from the previous comparison is \(540+10|S|+2e(S)-3T(S)\); the three choices have \((e(S),T(S))=(6,0),(9,0),(11,0)\). The replay verifies every new edge directly, including the local lower constraint that no edge loses all its pages.

```js

function witness(S){
 const P=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)P.push([i,j]);
 function old(u,v){if(u>v)[u,v]=[v,u];if(v<12)return u<6&&v>=6&&u!==v-6;if(u<12)return P[v-12].includes(u%6);return P[u-12].every(i=>!P[v-12].includes(i));}
 const idx=[],n=54+S.length;let r=0;for(let i=0;i<27;i++)idx[i]=Array.from({length:S.includes(i)?3:2},()=>r++);
 const A=Array.from({length:n},()=>new Uint8Array(n));let triangles=0,e=0;
 for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)if(old(i,j))for(let k=j+1;k<27;k++)if(old(i,k)&&old(j,k)){
  triangles++; const Q=[i,j,k].sort((x,y)=>idx[y].length-idx[x].length);
  const s=Q.filter(v=>idx[v].length===3).length;
  for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)idx[Q[a]].forEach((u,x)=>idx[Q[b]].forEach((v,y)=>{
   if(x===y&&a===0&&(b===1&&s>=1||b===2&&s===3))return;
   if(A[u][v])throw Error("two base pages");
   A[u][v]=A[v][u]=1;e++;
  }));
 }
 if(triangles!==45)throw Error("base count");
 const h=[0,0,0];
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(A[u][v]){
  let d=0;for(let w=0;w<n;w++)d+=A[u][w]&A[v][w];
  if(d!==1&&d!==2)throw Error("bad cap");
  h[d]++;
 }
 return [n,e,h.slice(1)];
}
const cases=[[0,1,2,9,10],[0,1,2,9,10,11],[0,1,2,3,6,10,11],[0,1,2,3,6,7,10,11]];

const checks=cases.map(witness);
if(JSON.stringify(checks)!==JSON.stringify([
 [59,602,[52,550]], [60,618,[48,570]], [61,632,[52,580]], [62,648,[48,600]]
]))throw Error("cap-two replay");
```
