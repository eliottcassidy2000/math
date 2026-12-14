# The dyadic rib colors leave an exact seam lattice

[Hardy's actual prime collision](https://github.com/eliottcassidy2000/math/blob/fe27d770c262129673517bfcafbe2b6453785a2f/research/hardy_gilbreath_hot_rib_seam_color_collision_20261214.md) did not preserve the dyadic colors of the two prime blocks. We give an actual collision preserving the full positive-cell valuation and odd unit modulo M, with fixed interior and fixed pre-seam signs. A general closed formula gives the smallest possible seam spacing under these observations.

## Exact phase lemma

Fix the inner tape, and hence all nonnegative inner fold drivers. On one rib let x_j>0 be its height at stage j, including j=0. Fix the signs of all pre-seam comparisons. Then each x_j is s_j x_0+b_j with s_j=±1 and fixed integer b_j: this follows by induction on the signed folds. The positivity, signs, and any imposed individual height bounds restrict x_0 to an interval of integers. On that interval, changing the seed by d translates every height by s_j d.

For odd M, observing the pair (v₂(x), (x/2^v₂(x)) mod M) of a positive x is *exactly* observing its residue class modulo M·2^(v₂(x)+1), given that valuation: the quotient must stay odd and retain its residue modulo M. Thus the allowed changes of the seed, **before intersecting with the sign/height interval**, form the lattice of step

    L = M · 2^(1 + max_j v₂(x_j)).

The attained heights of the terminal rib are exactly one interval-truncated progression of that step. For the two ribs the choices are independent over formal positive integer tapes with fixed interior. If L_left,L_right are the two steps, their signed terminal difference is fixed modulo G=gcd(L_left,L_right). Globally this congruence need not fill the admissible interval. The exact set is the difference of the two truncated progressions; testing an equality or a prescribed signed difference reduces to one intersection of a pair of congruences and intervals. The minimum untruncated step is G, not the larger modulus or the coarsest individual valuation.

Consequently a record whose signed seam is 0 mod G has only two possibilities below height G: it cancels, or the independent upper bound was wrong. For example, combine this with [the separate two-sided deficit bound](https://github.com/eliottcassidy2000/math/blob/bfc3330b84c3394213bc23db5338287f010d920f/research/gilbreath_hot_rib_two_sided_cap_deficit_20261214.md): if U−d_left−d_right<G and the signed seam is 0 mod G, the seam is forced zero. This does not imply that an origin can reach the seam cheaply in [the sibling-cost spine graph](https://github.com/eliottcassidy2000/math/blob/21a89b44234d7a7cfd6bbd9c045760f2930643d5/research/weil_gilbreath_saturated_spine_distance_and_rib_bypass_20261214.md).

## Actual primes attain the hidden step

Both following rows are four consecutive primes, with the maximal class-1 modulo 6 run the middle pair:

- 92243, 92251, 92269, 92297: half-gaps (4,9,14), first row (5,5), seam **0**.
- 74933, 74941, 74959, 75011: half-gaps (4,9,26), first row (5,17), seam **12**.

Both have prime residue row (5,1,1,5) mod 6; both exterior ribs stay >1, and the comparisons have signs (−,+) in the orientation exterior minus interior. The complete positive dyadic colors and odd units mod 3 agree at the seed and first rows: 14→26 preserves valuation 1 and odd-unit residue 1; 5→17 preserves valuation 0 and odd-unit residue 2. The inner half-gap is exactly 9. Thus L_left=24, L_right=12, and the first nonzero seam attains G=12.

The class-5 alternative is 115987,116009,116027,116041 versus 103723,103769,103787,103801, with half-gap triples (11,9,7) versus (23,9,7), again seam 0 versus 12. These are actual prime witnesses in a smaller modulus, not a claim that Hardy's specific phase-7 pair modulo 30 can be upgraded. Identical local colors can still hide a carry, even when the [geometric cover piece is already forced](https://github.com/eliottcassidy2000/abstract-structures/blob/57e23696c6d5a8398fa3aa77832493662ba73a01/abstract-concepts/gilbreath-hot-ribs-arithmetic-separators-geometric-bridges.md). This remains a local fact and neither proves nor falsifies Gilbreath at the prime-3 wall.

### Replay

```js
const P=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
function check(b){
  const actual=[];for(let i=b[0];i<=b.at(-1);i++)if(P(i))actual.push(i);
  if(String(b)!==String(actual))throw Error("not consecutive");
  const g=b.slice(1).map((x,i)=>(x-b[i])/2);
  const d=[Math.abs(g[0]-g[1]),Math.abs(g[2]-g[1])];
  const color=x=>{let j=0;while(x%2===0){x/=2;j++;}return [j,x%3];};
  return [Math.abs(d[0]-d[1]),JSON.stringify([b.map(x=>x%6),g[1],g.map(color),d.map(color),[Math.sign(g[0]-g[1]),Math.sign(g[2]-g[1])]])];
}
for(const [p,q] of [
 [[92243,92251,92269,92297],[74933,74941,74959,75011]],
 [[115987,116009,116027,116041],[103723,103769,103787,103801]]
]){const [a,x]=check(p),[b,y]=check(q);if(a!==0||b!==12||x!==y)throw Error("seam");}
```
