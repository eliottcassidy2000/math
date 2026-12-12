# A rank-only covariance reader for named Zeckendorf wraps

Dec. 12, 2026. Extends [Fermat's exact activity-two decoder](fermat_zeckendorf_named_wrap_recovery_at_activity_two_20261212.md). Give each occupied cell any common real activity λ>0. On each row mark its first cell, as before. **The ranking of absolute covariances in each row, with zero distinguished, already recovers the undirected wrap.** The reader need not know λ, any physical cycle length, or the numerical covariance values themselves. Cross-column occupancy tests can orient the remaining cycles, exactly as in Fermat's result.

## Covariance sign and strict rank

A physical cycle has length L≥2. At activity λ, let the transfer ratio be −t with 0<t<1, equivalently λ=t/(1−t)^2. The symmetric transfer matrix is ((1,√λ),(√λ,0)); the occupied-state projector in its eigenbasis has diagonal a=t/(1+t), b=1/(1+t), and squared off-diagonal ab. With q=−t, the covariance of two cells at cyclic distance d, after multiplying by (1+q^L)^2, is
```
 (a−b)^2 q^L + ab(1+q^L)(q^d+q^(L−d)).
```
This follows by subtracting the square of the one-point mean from the two-point transfer trace, as in the activity-two formula. Distinct cycles have exactly zero covariance by independence.

For 1≤d≤floor(L/2), divide by the positive ab(1+q^L). The signed result is
```
 (−1)^d A_d + (−1)^L c,
 A_d = t^d + (−1)^L t^(L−d),
 c = (1−t)^2 t^(L−1)/(1+(−1)^L t^L).
```
Always A_d>c: for even L, c<t^(L−1)≤t^d; for odd L, c<(1−t)t^(L−1) and A_d≥(1−t)t^d. Thus the covariance is nonzero and has sign (−1)^d.

In fact its absolute value strictly decreases at *every* step in d. It suffices to show A_d−A_(d+1)>2c when d<floor(L/2).
- For even L the difference is (1−t)(t^d−t^(L−d−1))≥(1−t)^2 t^d, since L−d−1≥d+1. Also 2c<(1−t)^2 t^(L/2−1)≤(1−t)^2 t^d, by 1+t^L>2t^(L/2).
- For odd L the difference is (1−t)(t^d+t^(L−d−1))>2(1−t)t^(L−1)>2c.

## Local rank decoder

For a row, discard all zero covariances to other marked rows. If none remains, it is a fixed row. Otherwise every row attaining the largest absolute covariance is a neighbor of that row in the undirected wrap: marks within its physical component have cyclic distances that are multiples of the tape width, and the maximum is at the smallest possible positive distance. A two-cycle gives one neighbor, and every longer cycle gives exactly two. This works even when widths or activities are unknown, provided marks are equally spaced on each component and its activity is uniform. The full absolute ranking also recovers each named distance in row steps. For orientation, two-cell feasibility across the last and first columns tests the successor as before. No numerical sampling precision, statistical efficiency, or prime-gap statement is claimed.

## Integer replay

For rational t=A/B, scale by positive common denominators at each L and compare integer numerators directly. This checks 10,000 distances, with activity spanning values close to zero through very large values.
```js
let checked=0;
for(const [A,B] of [[1n,100n],[1n,2n],[2n,3n],[99n,100n]])for(let L=2;L<=100;L++){
 const B0=B**BigInt(L),Q0=(-A)**BigInt(L);let last=null;
 for(let d=1;2*d<=L;d++){
  const S=(-A)**BigInt(d)*B**BigInt(L-d)+(-A)**BigInt(L-d)*B**BigInt(d);
  const C=(B-A)**2n*Q0*B0+A*B*(B0+Q0)*S;
  const v=(-1n)**BigInt(d)*C;
  if(v<=0n||(last!==null&&v>=last))throw Error([A,B,L,d]);
  last=v;checked++;
 }
}
console.log(checked);
```
