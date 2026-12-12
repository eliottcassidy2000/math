# Sharp third-row one-mark Gilbreath switch packing: the exponent 5/4

**Unconditional for prime-tuple admissibility, not prime occurrence.** For independent one-point, parity-preserving switches with disjoint guarded spans, the least span of \(k\) copies whose unions are admissible is \(\Theta(k(\log k)^{5/4})\) when erasure is allowed by the third difference row. Here a guarded switch is trimmed to eight half-gaps, and it changes only the mark between gaps 3 and 4 (indices start at 0). The upper construction first erases at row three. This improves [the sharp second-row exponent \(8/5\)](https://github.com/eliottcassidy2000/math/commit/17f57880a8fa42737d9cdc7b4a9d3fa835fe643b) by dropping the density of every proper marked subset, not just increasing full rank.

## A complement mechanism, not two identical lower rows

Let \(g=(g_0,\ldots,g_7)\) be the initial half-gaps. Move the mark by \(\delta>0\), changing the central two gaps to \(g_3+\delta,g_4-\delta\); call the result \(g'\). Impose the two equations
\[
 \delta=2(g_2-g_0)=2(g_5-g_7).
\]
There is an open cone of solutions in which the first comparison signs, for both variants, are \(-++-+-+\). The second comparison signs are \(+--++-\) for \(g\) and \(+++---\) for \(g'\). These are strict inequalities witnessed by
\[
 (10,5,17,24,19,25,15,18)
 \quad\longleftrightarrow\quad
 (10,5,17,38,5,25,15,18).
\]
On this cone the first row changes by \((0,0,\delta,2\delta,\delta,0,0)\). In the second row the four interior sites in the two variants are complements summing to \(\delta\), as the corresponding signs are opposite and the indicated first-row increments differ by \(\delta\) in absolute value. The two outside sites agree, with values \(g_2-g_0\) and \(g_5-g_7\), respectively, which are both \(\delta/2\). Consequently the *whole* second row is complemented around \(\delta/2\); taking absolute differences erases the move in row three. In the witness, row two is \((7,5,2,1,4,7)\) versus \((7,9,12,13,10,7)\), both yielding \((2,3,1,3,3)\) at row three. The cone can be restricted so row two is always different. The displacement is even in half-gap units, so the two variants have the same raw parity. The eight gaps include every depth-three comparison cone affected by the move, so arbitrary exterior material and joins do not change the equality.

## The two arithmetic relations have sparse overlap

Use mark coordinates \(y_0,\ldots,y_8\) plus \(y_9\), the alternative to \(y_4\), also in half-gap units. The two equations become
\[
 2y_0-2y_1-2y_2+2y_3+y_4-y_9=0,\qquad
 -2y_5+2y_6+2y_7-2y_8+y_4-y_9=0.
\]
The ten sites are linear forms of eight free integer coordinates: for instance choose the translation \(y_0\) and six of the raw gaps along with \(\delta/2\), eliminating \(g_2,g_7\). The two displayed relations generate the entire dependence space. A nonzero relation either uses one of the two supports of size six, or uses both, retaining at least eight sites. To contain the full two-dimensional dependence space, a marked subset must contain all ten sites. Thus for a proper dependent marked subset of size \(b\) the site/rank ratio is \(b/(b-1)\le6/5\). The full bank has ratio \(10/8=5/4\).

To meet the local admissibility premise, multiply the shape parameters by the product of primes up to ten, retaining the translation. Every prime up to ten sees one residue and larger primes cannot see every residue from ten sites. Homogeneous rank and all strict comparisons survive. [The rank-density packing theorem](https://github.com/eliottcassidy2000/math/commit/69678e5b5b653a6c15bc7d807795902366b3bc3d) now gives \(O(k(\log k)^{5/4})\) span for disjoint copies with admissible union. Fixed endpoints of each copy preserve all joins, so every combination has the same full difference tail from row three onward.

## Why no other fully guarded one-point switch can beat it

In any fixed sign chamber, the leftmost affected depth-three cell uses only \(g_0,\ldots,g_3\), with the rightmost raw gap changed by \(\delta\). A signed linear formula for that cell has coefficient \(+1\) or \(-1\) on its rightmost raw variable, because only one edge path reaches that endpoint. Equality between the two variants therefore imposes a linear equation with a nonzero coefficient on \(\delta\). This equation must also have some nonzero coefficient among \(g_0,\ldots,g_3\), or else it would force \(\delta=0\). Analogously the rightmost affected cell imposes an equation with a nonzero coefficient among \(g_4,\ldots,g_7\) and may also use \(\delta\), but no left gaps. Thus the two equality equations are independent. At ties one can assign either sign to a zero comparison and keep the resulting linear equation on that chamber; the endpoint coefficient still has absolute value one.

There are only finitely many sign chambers. Every genuine ten-site guarded switch lies in one of these linear families of dimension at most eight including translation. For an admissible union of many disjoint guarded switches, some family accounts for a fixed positive fraction, and the full ten-site bank alone has density at least \(10/8\). The lower half of the rank-density theorem yields the required \(\Omega(k(\log k)^{5/4})\). This lower bound uses admissibility of the *union*, not merely one selected variant.

The improvement rests on a row of exact complements whose two end conditions are independent and whose interior three equality conditions are structural. It is not a way to discard the arithmetic marks when testing actual primes.

## Archive draws and replay

- [Vitali/Fibonacci representatives](https://github.com/eliottcassidy2000/math/commit/59b8f0b131550f97a7146d299f023ccad10ac91e): choose a single geometric representative before counting alternatives. Here each accepted physical box contains one independent switch.
- [The \(K_4\) Fibonacci matching identity](https://github.com/eliottcassidy2000/math/commit/c348170fd7158ae032f137b281c82f9bdb1277ac): two different comparisons can read the same scalar. Here the two outer linear gap reads both produce half the shift.
- [Ferrers and simplex budget obstructions](https://github.com/eliottcassidy2000/math/commit/5a24e2a1f5b22e2ae5b165fe2138d9263c7e3945): a tight resource may be supported on a smaller chart. Here the exact ten-site dependency calculation checks that no hidden subchart still pays more than \(5/4\).

Replay checks the witness and all 1,023 nonempty rational coefficient subsets exactly using integer elimination.

```js
const A=[10,5,17,24,19,25,15,18], B=A.slice();
B[3]+=14;B[4]-=14;
const D=g=>g.slice(1).map((v,j)=>Math.abs(v-g[j]));
const a=D(D(A)),b=D(D(B));
if(a.every((v,j)=>v===b[j])||D(a).join()!=="2,3,1,3,3"||D(a).join()!==D(b).join())throw Error('witness');
const rel=[
 [2,-2,-2,2,1,0,0,0,0,-1],
 [0,0,0,0,1,-2,2,2,-2,-1]
];
function rank(A){
 A=A.map(u=>u.map(BigInt));let r=0;
 for(let j=0;j<10&&r<A.length;j++){
  const k=A.findIndex((x,i)=>i>=r&&x[j]!==0n);if(k<0)continue;
  [A[r],A[k]]=[A[k],A[r]];const p=A[r][j];
  for(let i=r+1;i<A.length;i++){const q=A[i][j];if(q)A[i]=A[i].map((v,h)=>p*v-q*A[r][h]);}
  r++;
 }
 return r;
}
for(let s=1;s<1024;s++){
 const rows=Array.from({length:10},(_,i)=>Array.from({length:10},(_,j)=>+(i===j))).filter((_,i)=>s&(1<<i));
 const r=rank(rel.concat(rows))-2;
 if(4*rows.length>5*r||(s===1023&&r!==8))throw Error([s,r]);
}
console.log({subsets:1023,witness:[a,b]});
```
