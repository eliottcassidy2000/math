# Where the odd cells must occur in a mixed terminal collar

The [terminal rank bound](https://github.com/eliottcassidy2000/math/commit/553ccdf342bafe22a2dbc7088467ec8948597472) and [universal overlap certificate](https://github.com/eliottcassidy2000/math/blob/4a36342c050a4197e3394d49dcf5734f694af669/research/gilbreath-terminal-collar-universal-overlap-determinant.md) force roughly half as many odd cells as the active column count. Here we locate the compulsory odd cells by residue, without improving the prime sieve or assuming a particular loss route. This applies to a first failure of either parity, even though the [38-bit two-word test](https://github.com/eliottcassidy2000/math/blob/4a6e6fb9feee45cc76d2f78810424e78defbf5d6/research/gilbreath-ranked-lucas-penultimate-and-three-loss-certificate.md) is stronger on the narrower question of a wholly even plateau in an odd failure.

Use the same notation: d is the first failure depth, h its height, ε=h mod 2, s the last preceding 1, and c=d−s. For an anchor-certified dyadic width P, take any shallow row 0≤e<P. Put n=s−e, w=P−e, and r=n mod P. Number the n+1 terminal row-e cells from 0, starting at column c. Define their **effective bits** by changing the very last bit by ε, exactly as in the anchor-rank proof.

**Every marked residue u=0,…,min(w,r+1)−1 must contain an effective 1.** This forces at least min(w,r+1)−ε·[r<w] actual odd cells and identifies their residue slots. In particular, if e>s mod P then r≥w, and **every one of the first w residues requires an actual odd cell**, with no endpoint exception. At P=2048 and e=32, whenever s mod 2048 is 0,…,31, all 2016 named residue slots are occupied by odd row-32 cells. The older phase-blind count there was 1008, with no named slots. When s≡2047 instead, at least 2015 slots are still forced.

With the [parallel 4,096-phase sliding rank certificate](https://github.com/eliottcassidy2000/math/blob/f88fb18faac5f9f026892129ed70f0a6b542eacd/research/gilbreath-collar-4096-newest-pivot-sliding-alignment.md) the same conclusion applies at d≥17,043,456. Row 32 then has all **4,064** named residues occupied by actual odd cells whenever s mod 4096 is below 32, and at least 4,063 occupied slots when s≡4095. The sliding certificate proves the consecutive window rank needed here, even though it does not assert full rank of the entire overlap matrix.

Against any P-periodic template, form the effective disagreement bits (including the same endpoint toggle). Then **at most one of those early residue slots can have no effective disagreement**. In particular a small exceptional set cannot all be concentrated in some convenient unrelated residues of the terminal word.

## The borrow seam occupies a single residue, and all mixing lands to its right

From the earlier theorem, the clipped anchored width-w unfolding of D_e=Δ^e B has full column rank, where B is the pre-failure Newton polynomial of degree s. The contribution to D_e from an effective 1 at terminal index j in its n+1-point interpolation window is
```
I_j(x) = binom(x,j) binom(x−j−1,n−j)   mod 2.
```
Write x=Pq+u with 0≤u<P and a=j mod P. The first factor is nonzero only when the low bits of a are a submask of u, so u≥a numerically. Therefore a borrow in computing x−j−1 can matter only at u=a. For u>a there is no borrow. If a>r, the low part of n−j is P+r−a, too large for the low part u−a−1 of x−j−1. If a≤r the low part of n−j is r−a, and nonzero contribution requires u−a−1≥r−a, or u>r. Consequently:
```
a>r: I_j is supported only in column a;
a≤r: I_j is supported in column a and possibly in columns u>r.
```
These facts hold for negative x too: separate quotient and remainder in (1+z)^(Pq+u)=(1+z^P)^q(1+z)^u as a formal series over F₂.

Thus each clipped column u≤r can receive contributions only from effective impulses at its own residue. A column receiving none would be identically zero on the anchor rows and contradict full rank. For the comparison with a periodic template, subtract its degree-<P Newton extension (for this comparison assume n≥P−1). Its unfolding is constant down every column. All columns missing effective disagreements would therefore be scalar multiples of a single constant vector in the original anchored matrix, and at most one such column is possible.

A separate quick degree check from the universal overlap matrix: if its rank is 2P, then s≥P(2P−1). Indeed every column O[:,u] uses only Newton functions of its block index q with degree ≤floor(s/P), by Lucas; the second half uses q+1 instead of q and does not change that degree bound. The row space of functions of q therefore has dimension at most floor(s/P)+1. In particular n≥P−1 in the universal-overlap examples, as needed above. This finite degree bound is separate from asymptotic or integer ancestry claims.

The idea is a marked residue version of the [Ferrers splitting-line calculation](https://github.com/eliottcassidy2000/math/commit/ae4e2ec9af10d3b81e886074413d53d1af2cfe88): the location of the carry survives quotienting even when the rank count does not. The [finite quadratic Pascal pulses](https://github.com/eliottcassidy2000/abstract-structures/commit/2c961d4605ece7858f09e3c84f76cbeda4bb06ef) also keep the named endpoint. Neither analogy is needed to infer an arithmetic gap value.

## Independent finite identity replay

The generalized-binomial calculation below checks the interpolation identity and support on 524,148 instances, including negative addresses.
```js
function bit(x,k){
 if(k<0)return 0;
 if(x<0)x=-x+k-1;
 return +((x&k)===k);
}
let checked=0;
for(const P of [2,4,8,16,32])for(let n=0;n<=3*P;n++)
 for(let j=0;j<=n;j++)for(let x=-P;x<2*P;x++){
  const a=j%P,r=n%P,u=((x%P)+P)%P;
  const v=bit(x,j)&bit(x-j-1,n-j);
  let direct=0;
  for(let k=j;k<=n;k++)direct^=bit(k,j)&bit(x,k);
  if(v!==direct||v&&(u<a||(u<=r&&u!==a)||(a>r&&u!==a)))throw [P,n,j,x];
  checked++;
 }
if(checked!==524148)throw checked;
```
