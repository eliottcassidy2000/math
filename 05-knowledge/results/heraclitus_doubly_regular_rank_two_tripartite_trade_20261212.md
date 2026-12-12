# Rank-two differences of doubly regular tournaments are odd tripartite trades

The [four-port distance estimate](https://github.com/eliottcassidy2000/math/commit/d5254b8a849e2ee44955f098600a74e4ede506f8) and the [flat-word bound](https://github.com/eliottcassidy2000/math/blob/899a7f0ec25275b8d7bde37fb47d63efd394a1d9/research/lagrange_doubly_regular_decoder_local_coherence_distance_20261212.md) constrain how many marked deck readings can differ. Rank is a different observer: X is invertible, so a difference of measured decks has the same rank as the difference of source sign matrices.

**Classification.** If different doubly regular sign matrices S,S' of order n satisfy rank(S−S')=2, their changed arrows form a complete tripartite graph on three **odd** nonempty parts (with possible isolated vertices). The directions are a signed three-cycle: assign each port a sign and multiply the reference cyclic orientation between its two parts by the product of the two signs. The signed totals on the parts are equal. The number of changed arcs is exactly n, so for part sizes a,b,c,
```
ab+bc+ca = n.
```
On the resulting skew plane S and S' are opposite; on its orthogonal complement they agree.

## The spectral rank-two statement

On the real centered space, divide both S,S' by sqrt(n) to get skew complex structures J,J' satisfying J²=(J')²=−I. Set A=(J+J')/2, K=(J−J')/2. Then AK+KA=0 and A²+K²=−I. The plane im K is preserved by A (because A commutes with K²); on it both operators are skew two-by-two, and anticommutation with nonzero K forces A=0. It follows that K²=−I on the plane. Outside the plane K=0. Restoring scale, C=(S−S')/2 has two nonzero singular values sqrt(n), so its squared Frobenius norm is 2n. Its entries are 0,±1, one sign at each orientation of a flipped edge, so it changes exactly n unordered arrows.

## How an integral sign plane becomes a three-part graph

Choose a pivot C_ab=1, and attach a two-coordinate column v_i=(C_ai,C_bi) to each vertex (changing the common determinant sign convention if necessary). The rank-two skew identity expresses C_ij as the determinant of v_i,v_j. Each coordinate is 0,±1. Nonzero columns lie on four possible unoriented lines: the two axes and the two diagonals. Both diagonal directions cannot appear: their determinant has magnitude two. Thus at most three directions occur; zero columns are isolated and all edges between different directions are changed.

Since C1=0, summing the columns gives zero (the pivot makes the coordinate plane faithful). With just two directions the signed total in each class is zero, so both sizes are even and the number of edges is even, impossible because n is odd. With three directions, using a signed choice of coordinate axes and, if needed, reversing the cyclic order, take direction representatives (1,0),(0,1),(−1,−1). Incorporate the representatives' signs into the class signs. The three interclass determinants give a directed three-cycle, and the two independent sums require the three signed totals to be equal. The three class sizes therefore have identical parity. Because their pair products sum to the odd n, all three sizes are odd.

## A converse test on a given board

Choose three nonempty classes and sign vectors f_A,f_B,f_C supported there, with entries ±1 on their classes. Define u=f_A−f_C, v=f_B−f_C, and C=uvᵀ−vuᵀ. Suppose the signs and cyclic class order are chosen so that S=C on the interclass arcs. Reversing just these arcs gives another doubly regular board exactly when:

1. The signed totals of f_A,f_B,f_C agree (so C1=0).
2. Each internal signed vector is killed by its own induced skew block, S_AA f_A|_A=0, and likewise in B and C.
3. Every exterior row sees equal signed sums into A, B and C.

Indeed 2 and 3 say (S−C) annihilates u,v: all of its interclass arcs there are zero. Thus R=S−C obeys RC=CR=0, so (R+C)²=(R−C)², and condition 1 preserves regularity. Conversely the normalized spectral-plane argument shows R annihilates u,v for a rank-two doubly regular trade, and the conditions follow. Within each class condition 2 is the regularity condition after applying its diagonal sign change, not regularity of the entire original induced order without that marking.

With two singleton parts the trade is exactly a transposition of those labels: their signs agree, they face opposite directions into the third class, and the exterior condition gives identical arrows to every other port. A nontransposition trade therefore needs at least n=1·3+3·3+3·1=15; if there are no singleton parts it needs at least 27. These are necessary arithmetic bounds, not existence claims at those orders.

## Check and interpretation

In the 240-board labeled Paley(7) class there are exactly 2,520 rank-two differences, all transposition pairs; an exact replay selects pairs differing at seven arrows and verifies C³=−7C. The smallest source edit distance in the same enumeration is six, so the lowest nonzero rank is **not** the same as the fewest changed arrows. These checks are not needed for the classification. The marked compression remembers signed orientations between three banks. Replacing this by the corresponding bipartite real-circulation picture misses a genuine parity obstruction.

## Paley(27) attains the three-nonsingleton bound

Let α satisfy α³−α+1=0 over F₃ (the cubic has no F₃ root). In the Paley tournament on F₂₇, use three partite sets
```
A = F₃,   B = 2α+F₃,   C = α+F₃.
```
The three elements of 2α+F₃ are squares: direct reduction gives
```
(2+2α+α²)² = 2α,
(1+α²)² = 1+2α,
(2+α+α²)² = 2+2α.
```
Thus the interclass arrows are A→B→C→A. Each internal three-vertex tournament is a directed cycle. Put all signs equal to +1. Then the switch matrix has rank two, is centered, and has 27 nonzero unordered entries. Its two nonzero singular values are sqrt(27) (skew rank two and Frobenius norm squared 54). For v in its image U the image of v under S agrees with the switch image on the nine selected ports (internal sign sums vanish and interclass arcs agree). The global norm identities ||S v||²=27||v||²=||Cv||² force the remaining coordinates of S v to be zero. Thus the switch qualifies by the converse test. Reversing the 27 cross arrows gives a doubly regular board and has no singleton class, attaining the theoretical minimum. This gives a structural role for 27 in this tournament setting, not an inference about the Collatz orbit of 27.

### Exact census from a fixed Paley(27) board

The only sorted odd size triples satisfying ab+bc+ca=27 are (1,1,13) and (3,3,3). For a=1 this follows from (b+1)(c+1)=28 with both factors even; for a≥3 the smallest triple already uses all 27 edges. The first case gives the 351 transpositions. Two distinct transpositions cannot give the same target: their product would be a double transposition (an involution, impossible for a tournament automorphism), or a three-cycle fixing all other vertices. A fixed exterior would make two of those rows disagree in at most one of the other n−2 positions, contradicting double regularity (they must disagree in (n−1)/2).

Normalize the common signed total of three size-three parts to positive. It is either 3 (all plus) or 1 (one negative per part). A marked triple is eligible if its internal sign switch gives a directed three-cycle. For any two disjoint eligible triples of the same type put an arrow between them if every signed cross comparison has that direction. **Every** directed triangle of these eligible triples yields a trade: with nine ports and 27 cross edges, the rank-two switch already spends the full S-norm of its skew plane on the selected ports; exterior balance follows from the same norm argument as above. Conversely every trade is such a triangle. The partition is recovered from the complete tripartite support; the signs are unique up to global negation once the cycle orientation is fixed, and reversing the cyclic class order cannot be absorbed by class signs (it would require all three sign products to be −1). Thus the triangle census is a census of distinct target boards.

Exact enumeration gives **39 all-plus trades and 702 mixed-sign trades**, or **1,092 rank-two neighbors** of the fixed Paley(27) board including transpositions. The 39 are geometrically the 13 affine-plane directions exhibited by multiplying the displayed plane by squares, each with three translates. The size-13 square group acts freely on two-dimensional F₃ subspaces: a nonidentity stabilizer is multiplication by a degree-three element, whose invariant nonzero subspaces are full. This supplies all 39 found in the all-plus lane; the mixed-sign count is an exact finite result, not a classification for arbitrary Paley orders.

```js
const n=27, dg=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)%3]
const cv=v=>v.reduce((s,a,i)=>s+((a%3+3)%3)*3**i,0)
const add=(x,y)=>cv(dg(x).map((v,i)=>v+dg(y)[i]))
const neg=x=>cv(dg(x).map(v=>-v))
function mul(x,y){
 const a=dg(x),b=dg(y),c=[0,0,0,0,0]
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=a[i]*b[j]
 for(let k=4;k>=3;k--){c[k-2]+=c[k];c[k-3]-=c[k]}
 return cv(c.slice(0,3))
}
const squares=new Set(Array.from({length:26},(_,i)=>mul(i+1,i+1)))
const S=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>
 i===j?0:squares.has(add(j,neg(i)))?1:-1))
const bins=[[],[]]
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
 const a=[i,j,k], mask=(1<<i)|(1<<j)|(1<<k)
 for(const m of [-1,0,1,2]){
  const s=[0,1,2].map(t=>t===m?-1:1), D=(u,v)=>s[u]*S[a[u]][a[v]]*s[v]
  if(D(0,1)===D(1,2)&&D(1,2)===D(2,0))bins[m===-1?0:1].push({a,s,mask})
 }
}
function census(v){
 const n=v.length,M=new Uint8Array(n*n), adj=v.map(()=>[])
 let edges=0, triangles=0
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const A=v[i], B=v[j]
  if(A.mask&B.mask)continue
  const z=A.s[0]*S[A.a[0]][B.a[0]]*B.s[0]
  if(!A.a.every((a,u)=>B.a.every((b,t)=>A.s[u]*S[a][b]*B.s[t]===z)))continue
  const [x,y]=z===1?[i,j]:[j,i];M[x*n+y]=1;adj[x].push(y);edges++
 }
 for(let i=0;i<n;i++)for(const j of adj[i])if(j>i)
  for(const k of adj[j])if(k>i&&M[k*n+i])triangles++
 return [n,edges,triangles]
}
const result=bins.map(census)
if(JSON.stringify(result)!==JSON.stringify([[819,468,39],[2106,9477,702]]))
 throw Error(JSON.stringify(result))
```
