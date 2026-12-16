# Connected conflict expansion for the two Gilbreath packet trains

The [mixed-wheel stride theorem](https://github.com/eliottcassidy2000/math/blob/3eb9a820542b708495a94f9eff4bff470a5eeed9/research/gilbreath-mixed-packet-wheel-density-and-first-conflict-term.md) isolates the unavoidable 12-mark matching. Counting *all* conflict edges next overestimates the necessary deletions because some edges share vertices. The first correction is one **17-mark triangle**, at types **6,3,6** and half-offsets **0,12,30**. After taking all pair densities exactly, that triangle improves the optimal mean stride by order (log y)^−3. A connected-motif expansion through four vertices has inverse-density error O((log y)^−30).

## Notation and expansion

Use E₃={0,3,8,18,29,32,53}, E₆={0,6,14,27,41,47,71}, phase 0 and 3 modulo 15 respectively, and the conflict cutoffs D=((60,63),(72,75)) in types 3,6. Two candidates are connected by a conflict edge if the positive displacement is less than D for the ordered types. Retain only locally admissible motifs, normalize the first start to 0, and for a motif Q let S_Q be the union of its translated mark sets. Write r_y(S)=product over 5<p≤y of (1−|S mod p|/p); the density of any normalized motif Q is r_y(S_Q)/15 by CRT. Count one copy anchored at its leftmost candidate.

Let A=r_y(E₃)+r_y(E₆); let B be the sum of r_y(S_Q) over all conflict edges and C its sum over all connected triples. For a connected four-vertex motif Q, let e(Q) be its number of edges, t(Q) its number of connected induced triples, and τ(Q) its minimum vertex-cover size. Put K=sum of (τ(Q)−e(Q)+t(Q))r_y(S_Q) over these quadruples. If T_y is the optimal mean half-stride, then
```
15/T_y = A − B + C − K + O((log y)^−30).
```
Omitting K gives error O((log y)^−22). In particular if S* is the unique 17-mark triple below,
```
T_y = 15/(A−B) − 15 r_y(S*)/(A−B)^2 + O((log y)^−4).
```
The latter compares the real optimum to the **full** pair-only estimate, not just to the leading 12-mark truncation.

## Why local counting gives the global optimum

In a period, admissible candidate sets are independent sets of the conflict graph. The exact number of required deletions is τ, additive over components. It equals e−t on components up to three vertices: a connected triple with two or three edges costs one or two deletions respectively, so the pair count overstates by one. Adding the stated four-vertex weight makes the formula exact on every component up to four vertices.

A larger component has each vertex in a connected set of five vertices: grow a tree from that vertex. Conflict degree is bounded by a constant independent of y, so edges, triples, quadruples and τ contributed by the larger components are all bounded by a constant times their vertex count. That count is at most five times the number of connected five-sets. The same argument with four-sets treats the expansion omitting K. For large y the period exceeds ten times the maximum edge displacement, so the bounded connected sets have unique line representatives up to translation even when they cross the period seam. Their normalized shapes are among the finite enumeration below. An admissible k-mark shape has density O((log y)^−k), since beyond its finite width all its residues are distinct.

Every locally admissible connected quadruple has ≥22 distinct marks and every five-set ≥30. Exactly one connected triple has ≤17 marks, and its shape is
```
{0,6,12,14,15,20,27,30,36,41,44,47,57,65,71,77,101}.
```
All three pairs in that motif conflict. The motif is admissible, so its density is asymptotic to a positive constant times (log y)^−17. That proves the claimed nonzero first interaction term. The [earlier shared-owner distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/59dbea8bb04d30d48341f2e9e608f81037a09655/abstract-concepts/gilbreath-shared-residue-cover-versus-consecutive-prime-realization.md) is relevant here: pairwise conflict counts are not additive when they charge a common physical start.

## Exact overlap replay
```js
const E=[[0,3,8,18,29,32,53],[0,6,14,27,41,47,71]],D=[[60,63],[72,75]],ph=[0,3];
const p=[7,11,13,17,19,23,29,31];
const mod=(a,p)=>(a%p+p)%p;
const clash=([a,h],[b,k])=>k-h<D[a][b];
const shape=X=>[...new Set(X.flatMap(([a,h])=>E[a].map(i=>i+h)))].sort((a,b)=>a-b);
const adm=S=>p.every(q=>q>S.length||new Set(S.map(x=>x%q)).size<q);
const rows=[];
function grow(X,k){
 if(X.length===k){const S=shape(X);if(adm(S))rows.push([X,S]);return}
 const hmax=Math.max(...X.map(([a,h])=>h+Math.max(...D[a])));
 for(let a=0;a<2;a++)for(let h=X.at(-1)[1]+1;h<hmax;h++)
  if(!mod(h-ph[a]+ph[X[0][0]],15)&&X.some(z=>clash(z,[a,h])))grow([...X,[a,h]],k);
}
const census=[];
for(let k=2;k<=5;k++){
 rows.length=0;for(let a=0;a<2;a++)grow([[a,0]],k);
 const lo=Math.min(...rows.map(x=>x[1].length));
 census.push([rows.length,lo,rows.filter(x=>x[1].length===lo).length]);
 if(k===3&&JSON.stringify(rows.find(x=>x[1].length===lo)[0])!=="[[1,0],[0,12],[1,30]]")throw Error("triangle");
}
if(JSON.stringify(census)!=="[[12,12,1],[27,17,1],[19,22,1],[4,30,3]]")throw Error("census");
```

A connected sorted set has each newly appended vertex adjacent to a previous one: if one initial cut has no edge from the first new vertex to the left, the next starts of either type cannot jump back across that cut. More explicitly the resulting induction uses: starts of one fixed type occur 15 apart, and the type difference changes the left-to-right cutoff by only 3, so passing a start altogether cannot create a later edge into the same prefix. Thus the enumeration does not omit disconnected prefixes of a connected final set.

These densities concern the finite-wheel optimum, not the existence or frequency of any corresponding train of consecutive primes.

## All orders: alternating unit weights from proper intervals

The entire connected-motif coefficient sequence is simpler than the separate four-vertex expression suggests. Encode type 3 by a=0 and type 6 by a=1, and write a start as h=15z+3a after the common shift. Since D_ab=60+12a+3b, the directed conflict condition is exactly z_b−z_a<4+a. Thus candidates are intervals [z,z+4+a), and edges are overlaps. Left-end order is the actual start order (type 3 comes first at a tie); right endpoints are nondecreasing in that order. This is why removing the leftmost candidate from a connected motif leaves it connected and why greedy selection of the leftmost candidate is maximum: it removes the fewest potential later selections among all possible first choices.

For a fixed ordered motif S, define the induced-subset coefficient of a statistic F by
```
m_F(S) = sum over U ⊆ S of (−1)^(|S|−|U|) F(U).
```
For disconnected S, the coefficient of either independence number α or deletion number τ is zero by component additivity. For connected |S|≥2, let v be the leftmost candidate; it has a neighbor. On all subsets U containing v the greedy rule gives α(U)=1+α(U minus v and all its neighbors). This expression is independent of including or omitting any fixed neighbor of v; their two terms cancel in m_α. The terms not containing v give −m_α(S minus v). The latter graph is connected, and a singleton has coefficient one. Hence **m_α(S)=(−1)^(|S|−1)**, and **m_τ(S)=(−1)^|S|** for connected |S|≥2. In particular all quadruples have weight +1.

For any fixed truncation order k, replace the deletion contribution by the alternating sum over connected motif densities through k. The error is bounded by a constant (depending on k) times the density of connected (k+1)-sets, exactly as in the four-vertex proof. This is an asymptotic expansion at each fixed order, not an assertion of convergence of an infinite sum on the circular wheel.

## Exact 64-term closure at the 17-wheel

The expansion actually terminates, and not just asymptotically. Filtering connected prefixes with only 7,11,13 leaves **two** connected six-sets. Both exhaust the residues at 17. Hence, for every y≥17, all conflict components have at most five vertices. All their bounded representatives on the circle unwrap without ambiguity; a component wrapping all the way around would contain a connected six-set. The cutoff 17 is sharp since the two six-sets at y=13 each occur in the wheel by CRT.

There are exactly 2,12,27,19,4 connected motif types of sizes 1 through 5. No later prime excludes any of them: check the primes from 19 through 31 directly, and each shape has ≤35 marks. Consequently **15/T_y is the exact alternating sum of 64 named CRT products** for every y≥17. The two singletons have plus sign, and the signs alternate by motif size. The number 64 is a census result here, not a presumed bijection to tournament tilings. The motif library and its signed sum are reproducible with the code below.

```js
const E=[[0,3,8,18,29,32,53],[0,6,14,27,41,47,71]],D=[[60,63],[72,75]],ph=[0,3];
const P=[7,11,13,17,19,23,29,31],mod=(a,p)=>(a%p+p)%p;
const shape=X=>[...new Set(X.flatMap(([a,h])=>E[a].map(i=>i+h)))].sort((a,b)=>a-b);
function all(y){
 let X=[[[0,0]],[[1,0]]];const levels=[X];
 for(let n=2;n<=6;n++){
  const out=[];
  for(const A of X){
   const [b,j]=A.at(-1);
   for(let a=0;a<2;a++)for(let h=j+1;h<j+D[b][a];h++)if(!mod(h-ph[a]+ph[A[0][0]],15)){
    const Y=[...A,[a,h]],S=shape(Y);
    if(P.filter(p=>p<=y&&p<=S.length).every(p=>new Set(S.map(x=>x%p)).size<p))out.push(Y);
   }
  }
  levels.push(X=out);
 }
 return levels;
}
for(const [y,want] of [[13,"2,12,28,22,9,2"],[17,"2,12,27,19,4,0"],[31,"2,12,27,19,4,0"]])
 if(all(y).map(L=>L.length).join()!==want)throw Error("termination");
const shapes=all(17).flatMap((L,j)=>L.map(A=>[j%2?-1:1,shape(A)]));
if(shapes.length!==64)throw Error("census");
```
