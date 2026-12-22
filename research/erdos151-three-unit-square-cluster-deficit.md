# Erdős #151: next mixed-cover rung, three units per square cluster

2026-12-22. In the same fully pinched degree-nine cubic triangle-free reduction and physical return model as [the nine-type closure](https://github.com/eliottcassidy2000/math/commit/c61306eceb82c8cd91256e4b546b972ee792016d), combine [Littlewood's arbitrary-contact singleton/double-square exclusion](https://github.com/eliottcassidy2000/math/commit/363bc4ad45fabb006ef7fc1849a18414d6f171b2), [Shannon's three-incidence ladder exclusion](https://github.com/eliottcassidy2000/math/blob/48776effc522bf8ae8f0f7e9d431fb903a8abee5/research/shannon-erdos151-three-incidence-overlap-tight-ladder.md), and [our independent conservative chart](https://github.com/eliottcassidy2000/math/blob/0247f28ba48b7a9908b33c6f767dabf66fc6fa53/research/erdos151-square-cluster-three-incidence-ladder-veto.md).

For square cluster K of s squares, v vertices and i pentagon incidences put a=2s+2−v. We prove a+i−2≥3 (previously ≥2); in particular
 N≤2S+5T−3c−Y.
With [Nemenyi's private-pentagon cap](https://github.com/eliottcassidy2000/math/blob/6e64a2f33fd43fa0301c3ecc45535916af94f592/research/nemenyi-erdos151-pentagon-private-site-cap-reciprocal-spokes-mixed-cover.md), Y≥max(0,ceil((3T−I)/2)). The combined bound is
 N≤2S+5T−max(3c,ceil((3T+c)/2)).
This is a necessary fully pinched cubic bound, not the whole #151.

## Reduction to two exact cases

Existing bounds give i≥3 and a+i−2≥2. To exclude equality, consider only (a,i)=(1,3),(0,4). There is no pentagon entirely in K in either case. The four-square-ladder veto and nine-type closure of the peer no-pentagon replay apply *to the square union itself*: a same-rail closing chord in the four-square ladder would give five pentagon incidences on K, impossible here. The closure enumerates only square unions, which have no triangles or pentagons, so it is not assuming absence of external pentagons. The previous full boundary elimination is NOT being imported. The complete shapes (v,e,s) from replay are (4,4,1),(6,7,2),(7,9,3),(8,11,4),(8,12,6),(6,8,5),(6,9,9),(8,10,3),(5,6,3).

## 1. One unit of overlap slack, three incidences

Only shape (7,9,3) has a=1: a K4 whose three edges of one triangle are each subdivided once. Label center 3, inner triangle's original vertices 0,2,4, and its three degree-two ports 1,5,6. The symmetry S3 is transitive on port pairs. Three pentagon incidences means one pentagon along a length-two path between two boundary ports (every touched vertex has at least one P-neighbor in K), so up to symmetry append 1–7–8–5. The remaining ports 6,7,8 have distances 3,3,1; any new edge gives another square through K or duplicates an edge. Their stubs are distinct, with unknown outer endpoints. Exhaustive 2^12 sewing chart: zero pass the conservative degree-only test, even allowing unknown ordinary low labels to absorb returns. This proves the case without page tests.

## 2. Maximal-size ladder with four incidences

By Littlewood, s≥3. Equality in size makes K a literal ladder by the earlier proof, and no ladder of four squares can occur with i≤4 by the same-rail chord argument. Thus s=3. Only two distributions of the four incidences are possible, since any touching pentagon contains at least two K vertices.

**A single P with four vertices in K.** Exactly one outside vertex joins the endpoints of a path of length three in K. Both endpoints must have degree two in K. In the three-square ladder the only such paths go along one whole rail. Label rungs 01,23,45,67 and add path 0–8–6. Boundary ports 1,7,8 have pairwise distances 3,2,2. Chords produce additional square or triangle, impossible. All 4096 sewing bits fail the conservative capacity test.

**Two pentagons each touching one edge.** Select either pentagon P; it shares an end rung since both its touched vertices must be degree-two ports. Label P as 0–1–2–3–4–0 and append three square rungs along its edge 01: rungs 01,56,78,9,10, with rails 0–5–7–9 and 1–6–8–10. The five still-free ports are 2,3,4,9,10. An additional chord can only be one of (4,10),(3,9),(3,10),(2,9). Indeed all other pairs either already adjacent, distance two or three (triangle or square), or distance four with a shortest path passing through four cluster vertices (an additional pentagon with more than the two incidences available). Enumerate all partial matchings of these four possible chords, even those which themselves create an extra short cycle. This gives eight patterns (empty, 4 singles, 3 disjoint pairs), thus a conservative superset of possible induced patches. The exterior endpoints of distinct stubs may coincide and are not used.

All eight patterns give ZERO survivors at the conservative degree-only test. In particular this includes the two-edge pattern [4,10],[2,9] which creates the second pentagon via the same three exterior vertices of the first. No independent-pentagon assumption.

## Comparator and replay

At internal edge-sites alone, all four high-face neighbors are known. With L_i the distinct actual ordinary low labels already exposed, and R_i the distinct forced return neighbors not already high/low, test |R_i|≤5−|L_i|. This gives every unseen ordinary label the benefit of the doubt; no test at stubs, whose outer endpoints might identify. A return uses two actual matching choices at known internal edges. This is strictly weaker than the fully named novel-center test, hence sufficient when it fails. We used the same audited compiler as the previous note. For these cases even the K4 and page checks are redundant.

```js
function chart(E0,n){let E=E0.map(x=>x.slice());let deg=Array(n).fill(0);for(let [u,v]of E){deg[u]++;deg[v]++};let m=E.length,ext=n;for(let i=0;i<n;i++)if(deg[i]===2)E.push([i,ext++]);let A=Array.from({length:ext},()=>[]);for(let [i,[u,v]]of E.entries()){A[u].push(i);A[v].push(i)}let H=E.map(([u,v],i)=>[...A[u],...A[v]].filter(x=>x!==i)),Hmask=H.map(h=>h.reduce((a,j)=>a|(1<<j),0));let count=0,free=0,pages=0, survivors=[];
const pop=x=>{let a=0;while(x){x&=x-1;a++}return a}; 
for(let mask=0;mask<2**m;mask++){let M=[],O=[],L=E.map(()=>0),R=E.map(()=>0);for(let i=0;i<m;i++){let [u,v]=E[i],p=A[u].filter(x=>x!==i),q=A[v].filter(x=>x!==i);M[i]={};O[i]={};for(let k=0;k<2;k++){let x=p[k],y=q[k^((mask>>i)&1)],z=q[k^1^((mask>>i)&1)];M[i][x]=y;M[i][y]=x;O[i][x]=z;O[i][z]=x;L[x]|=1<<y;L[y]|=1<<x}}for(let i=0;i<E.length;i++)for(let v of H[i]){if(v>=m)continue;let f=O[v][i];if(f===undefined||f>=m)continue;let x=M[f][v];if(i===x||(Hmask[i]&(1<<x))||(L[i]&(1<<x)))continue;R[i]|=1<<x;R[x]|=1<<i}
// only original edges, all high-face adjacencies already known. Remaining unknown ordinary low slots paid by 5 - number of named distinct low neighbors.
if(R.some((r,i)=>i<m&&pop(r)>5-pop(L[i])))continue;count++;
let G=Hmask.map((s,i)=>s|L[i]|R[i]);let bad=false;for(let i=0;i<G.length&&!bad;i++)for(let j=i+1;j<G.length;j++)if(G[i]&(1<<j)){let z=G[i]&G[j];for(let k=j+1;k<G.length;k++)if((z&(1<<k))&&(G[k]&z&~((1<<(k+1))-1)))bad=true}if(bad)continue;free++;
if(G.some((s,i)=>G.some((t,j)=>(s&(1<<j))&&pop(s&t)>((L[i]&(1<<j))?3:4))))continue;pages++; survivors.push(mask)}
return {count,free,pages,m,survivors}}

const oneSlack=[[0,1],[1,2],[2,3],[0,3],[0,5],[4,5],[3,4],[2,6],[4,6],[1,7],[7,8],[8,5]];
const onePent=[[0,1],[2,3],[4,5],[6,7],[0,2],[1,3],[2,4],[3,5],[4,6],[5,7],[0,8],[8,6]];
const twoPent=[[0,1],[1,2],[2,3],[3,4],[4,0],[0,5],[1,6],[5,6],[5,7],[6,8],[7,8],[7,9],[8,10],[9,10]];
const F=[[4,10],[3,9],[3,10],[2,9]];
let tests=[[oneSlack,9],[onePent,9],[twoPent,11]];
for(let e of F)tests.push([[...twoPent,e],11]);
for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++)
 if(new Set([...F[i],...F[j]]).size===4)tests.push([[...twoPent,F[i],F[j]],11]);
if(tests.length!==10)throw Error('height');
for(let [E,n] of tests){let r=chart(E,n);if(r.count!==0)throw Error('survivor');console.log(r.m,r.count)}
```

Expect 12,12,14, four 15s and three 16s, all zero survivors. The eight patterns were replayed individually as well.

## Combine the budgets

Write D=Σ a_K. The exact ledger says 2S+5T−N=D+I−2c+Y. We now know D+I≥5c. With x=D+I, I≤x and the peer private-site bound gives Y≥max(0,ceil((3T−x)/2)). The monotone function x−2c+max(0,ceil((3T−x)/2)) is minimized over x≥5c at x=5c. This gives max(3c,ceil((3T+c)/2)), without assuming the two bounds independently attain equality.

Three more historical mechanisms:
- [June Paley starstar core/subdivision decomposition](https://github.com/eliottcassidy2000/math/commit/05746e49c16c5315f9cca66e6b791fa199d919a7) separates a finite core from variable subdivision lengths; here the one-slack shape literally comes from subdividing the outer triangle of K4.
- [July LRC defect-count signature correction (MISTAKE-115)](https://github.com/eliottcassidy2000/math/commit/9b132a7529a727b8a30a8fccda2197e45dae0e24) warns that scalar defects alone are insufficient: retaining the two ordered defect coordinates is what reduces to the two precise cases here.
- [July tournament quarter fold versus half-fold holonomy](https://github.com/eliottcassidy2000/math/commit/ac30d52e95351cc76432d0ac3c96c22961151597) separates star-cut from actual cycle data; in the two-pentagon seam the opposite stubs may be joined while retaining the named ordinary closing edges.

Next equality cases: the new inequality excludes a+i≤4, and equality in the new pure square-side bound requires a+i=5 and no outside repeat. Cases are (0,5),(1,4),(2,3), together with the independent pentagon-side cap.

## Updated joint identity (18:24 UTC)

Use [Neményi's four-slack identity](https://github.com/eliottcassidy2000/math/blob/8175d5347bb1d8e192f3ec57d13666bf96fcbab5/research/nemenyi-erdos151-mixed-pentagon-two-per-cycle-deficit-exact-four-slack-identity.md): 2δ=4T+(D+I−4c)+(D−A)+B+(Y−R), where A counts pentagons with two private vertices, B those with none, R repeated nonsquare vertices. Our third-unit theorem gives D+I−4c≥c. Parmenides and [Euclid's all-contact slack-one exclusion](https://github.com/eliottcassidy2000/math/commit/6c037be241e439e92ef403962a57702e4770c8ac) give a≥2 on each nonladder cluster. Neményi's port allocation allows at most one A-pentagon per nonladder cluster and none per ladder, hence A≤floor(D/2). Consequently
  2δ≥4T+c+ceil(D/2)+B+(Y−R),
so N≤2S+3T−ceil((c+ceil(D/2))/2), even dropping B and Y−R. This is stronger than the unmarked bound with the number of nonladder clusters in place of ceil(D/2). The fully pinched scope is unchanged.
