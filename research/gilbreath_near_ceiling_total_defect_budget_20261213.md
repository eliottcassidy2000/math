# Total boundary-distance budget for a near-maximal Gilbreath apex

The [sharp one-leaf near-ceiling theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/32f4e8f9e702afb242cb0c7794015d18734eeb68/abstract-concepts/gilbreath-near-ceiling-sharp-binomial-stability.md) bounds any individual ancestor. Here the quantity is the **sum** of all leaf distances to $\{0,H\}$, without paying independently for every leaf. Let $d$ be the cone depth and $H-\epsilon$ its apex, with all leaves in $[0,H]$.

**Result.** There is an all-depth triangular backward recurrence for an upper bound $P_d\epsilon$ on this sum. Its exact evaluation for $1\le d\le128$ gives $P_d=\binom d{\lfloor d/2\rfloor}$, which is attained at every checked depth and for arbitrary positive integer loss by taking a sufficiently high cap. The equality of the recurrence with this binomial at untested depths is not claimed here. For a high path fixed to one extreme boundary, there is an exact formula at every depth; no enumeration of amplitudes is needed.

## Fix the high path and distribute its one budget

Follow the higher parent at every backward step. At time $t$ the row has $t+1$ sites and the high index is $k$, so put $l=t-k$. Write $H-e_t$ for its height. Then $e_0=\epsilon$, $e_{t+1}\le e_t$, and the low parent is exactly $e_t-e_{t+1}$. A hold keeps $k$ fixed and increases $l$; an increase of $k$ keeps $l$ fixed.

For each other site keep its distance to $H\mathbb Z$. Since $d_H(x,y)=d_H(|x-y|,0)$ on the circle of circumference $H$, the wider parent's distances on either side are bounded by suffix sums from its inner edge (reflect the right side). A hold injects $e_{t+1}$ at all $k$ old left positions and $e_t-e_{t+1}$ at all $l+1$ right positions, including the newly opened inner site. An increase swaps these roles between left and right. This is the triangle inequality used in the one-leaf proof, now accounting for **all** contributions. A newly opened inner position never receives an older source because the suffix sums transport outward.

Decompose $\epsilon$ into nonnegative units, each carried until a single drop or until the final high leaf. For one unit, consider the contribution to the final *sum*, not just the outer endpoint. A source of size one on the innermost $m$ positions, with $j$ suffix steps still to come and with newer positions inserted only on the inside, contributes $\binom{m+j}{m-1}$: for $j=0$ this is $m$, and iterated hockey-stick summation proves the rest. For $m=0$ use zero. Thus, with states $(k,l)$ and $k+l\le d$, one kept unit has four possible next actions:
```
hold and keep:     binom(d−l−1,k−1) + P(k,l+1)
increase and keep: binom(d−k−1,l−1) + P(k+1,l)
hold and drop:     binom(d−k,l)
increase and drop: binom(d−l,k).
```
Take the maximum of these four and initialize $P(k,l)=1$ on $k+l=d$ (the unit supplies at most one at the high leaf). The original loss budget contributes at most $P_d\epsilon$, with $P_d=P(0,0)$. This is an analytic inequality for every depth; the arithmetic evaluation, not the inequality, is finite-scope. It treats each unit as free to choose a potentially different path, so it is an upper relaxation before matching the sharp lower construction.

## Exact boundary-conditioned sum and witness

If the high path stays on the left edge, write $a_t=e_t-e_{t+1}$ for $0\le t<d$. These are the successive left edge values in the tail with the high endpoint removed. If $y_j$ is its $j$th starting value, $y_j\le\sum_{t\le j}\binom jt a_t$: iterate the elementary inequality that the next height is at most the current height plus their absolute difference. Thus the total leaf distances satisfy
```
sum_i dist(x_i,H Z) <= e_d + sum_(0<=t<d) binom(d,t+1) a_t .
```
This bound is **simultaneously attainable for every prescribed drop profile** with nonnegative integer entries, for large enough $H$. Take the endpoint height $H-e_d$ and tail $y_j=\sum_{t\le j}\binom jt a_t$. Successive signed differences shift the nonnegative binomial coefficients, so they equal the absolute differences and expose precisely $a_0,a_1,\ldots$. Choose $H$ large enough that all tail heights are at most $H/2$ and the endpoint stays the larger parent; its final height is $H-\epsilon$. The tail distances equal the tail heights and the bound is equality. In particular a single drop at $t$ attaining the central binomial gives the all-depth lower witness for the unrestricted sum. This is a literal shifted-simplex synthesis, not a model of prime gaps.

The resulting leaf budget can exclude any hypothesized near-maximal apex once the *combined* confirmed interior distances exceed it. It complements the [mirror-gap bound](https://github.com/eliottcassidy2000/math/commit/8caa922f50d3872f6100d5da4e03c62824e36c26), which instead uses the smallest positive distance and can be depth-independent when no near-endpoint leaves occur. Neither lemma supplies those marks in real positive-depth prime cones.

## Exact integer replay of the relaxation

```js
const D=128;
const C=Array.from({length:D+1},(_,n)=>Array(n+1).fill(1n));
for(let n=2;n<=D;n++)for(let k=1;k<n;k++)C[n][k]=C[n-1][k-1]+C[n-1][k];
const B=(n,k)=>C[n]?.[k]||0n;
const max=(...xs)=>xs.reduce((a,b)=>a>b?a:b);
for(let d=1;d<=D;d++){
 const P=Array.from({length:d+1},()=>Array(d+1).fill(1n));
 for(let t=d-1;t>=0;t--)for(let k=0;k<=t;k++){
  const l=t-k;
  P[k][l]=max(B(d-l-1,k-1)+P[k][l+1],B(d-k-1,l-1)+P[k+1][l],B(d-k,l),B(d-l,k));
 }
 if(P[0][0]!==B(d,Math.floor(d/2)))throw Error(d);
}
console.log(D);
```

**Subsequent closure of the all-depth constant.** The [first-turn ballot argument](https://github.com/eliottcassidy2000/math/commit/9c0d911bcb0c2e16bf9a9028623a0f00957c8aec) proves that the recurrence equals the central binomial at every depth. The check through 128 and the exact boundary-conditioned formula here were the earlier partial and remain useful independently.
