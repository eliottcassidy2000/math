# A sharp residue-mass tariff for the odd three-loss plateau

This strengthens the [unmatched-prime count](https://github.com/eliottcassidy2000/each-problem/blob/2cccf206ab8c09472951f4c71f99ff01242fff43/gilbreath/synchronized-wheel-unmatched-prime-mass-repair-density.md) by pricing the distance that each occurrence must move, not merely whether a cheap edge is possible. It also complements the [every-subinterval floor](https://github.com/eliottcassidy2000/math/blob/622a18a8a7dfb9b58e7d08a874d9f32afc157f2f/research/gilbreath-three-loss-short-interval-density-obstruction.md). The first result below is finite and holds on every actual prime subblock; the sharpness claim concerns only the modular relaxation. Ramanujan and Lagrange independently obtain the same exact 15,015 tariff; see [Ramanujan's proof](https://github.com/eliottcassidy2000/math/blob/a2fafe393a18f65f6b1b451a204036b5dfe7f2e5/research/ramanujan_gilbreath_wheel_directed_transport_prime_class_tariff.md) and [Lagrange's histogram proof](https://github.com/eliottcassidy2000/each-problem/blob/e4b67cfeeeccf8996988d014ef0f29f5ac3322de/gilbreath/synchronized-wheel-uniform-prime-mass-transport.md). The additional synchronized 255,255 replay below raises the tariff to 52075/2048 per gap in that wheel.

Let W>1 be odd, H coprime to W, and let every marked gap be 2(1+Ht_i), t_i≥0, with prime labels x_i that are units modulo W. Put u_i=−x_i/(2H) mod W and d=−H⁻¹ mod W, in 1,…,W−1. Then u_(i+1)=u_i+d−t_i mod W. For a cut c, set L_c(u)=[u−c]_W in 0,…,W−1 and let B_c count the first n prime labels (exclude the terminal label) whose coordinates satisfy L_c(u_i)≥W−d. Residue classes of the initial label and final label determine a boundary correction. Exactly,
```
sum t_i >= n*d − W*B_c + L_c(u_0) − L_c(u_n).
```
Indeed t_i is congruent to L_c(u_i+d)−L_c(u_(i+1)), an integer between −(W−1) and W−1. Nonnegativity of t_i gives the inequality before summing. The difference L_c(u_i+d)−L_c(u_i) is d or d−W according to the one cyclic interval counted by B_c. Thus the entire finite test can be applied with one marked residue-mass count, not a full observed transition matrix. Maximize over cuts when counts are known.

## Sharp under uniform marginals, without actual-prime realization

In the uniform stationary relaxation, send one token from each shifted unit u+d to the set of units, one token per target. Cost is distance moving backwards around the W-cycle. Set F_i to the mass crossing the edge i→i−1. With b_i=1_{i−d unit}−1_{i unit}, conservation is F_i−F_(i+1)=b_i. The nonnegative solution of least total cost is
```
F_i = max_j P_j − P_i,    P_i = sum_{0 <= j < i} b_j.
```
It has at least one zero edge. Cut there, leaving a directed path; a nonnegative integral flow with unit supplies and demands decomposes into token paths, including zero-length ones. Thus it is a permutation of the original unit states, attaining the cut lower bound, with no minimal cyclic arc crossing that cut. This proves the exact minimum average t for uniform stationary marginals. If a single modular finite walk is preferred, repeat each permutation cycle the same large number of times and connect them by the appropriate residue edges (each costs at most W−1). Connector contributions tend to zero. This does not give consecutive primes.

## Synchronized classes

For H≡−2 mod W, the coordinate is x/4 and d=(W+1)/2. The exact answers are

| W | unit states | example optimal cut | total t | mean per gap |
|---:|---:|---:|---:|---:|
| 3 | 2 | 1 | 1 | 1/2 |
| 15 | 8 | 11 | 19 | 19/8 |
| 105 | 48 | 58 | 234 | 39/8 |
| 1155 | 480 | 58 | 4860 | 81/8 |
| 15015 | 5760 | 58 | 92970 | 1033/64 |
| 255255 | 92160 | 5141 | 2343375 | 52075/2048 |

For W=15015, the distinguished interval contains 2,874 of the 5,760 units and its complement 2,886. In particular even this 12-class imbalance matters when multiplied by W. Equidistribution in that wheel costs 16.140625 quotient units per gap, not per pair. A bound on an actual subinterval requires a bound on its *prime* residue mass. For example, on a physical window (A,A+A^θ] fully inside the plateau, fixed-W prime equidistribution for 7/12<θ<1 follows from the Huxley–Iwaniec range for fixed modulus, as recorded on [p. 530 of Perelli–Pintz–Salerno](https://www.numdam.org/item/ASNSP_1984_4_11_4_529_0.pdf#page=3) (take a sufficiently small positive modulus exponent). Thus for W=15015, physical length per gap averages at least 2+2H(1033/64−o(1)), giving the necessary upper bound H≤(32/1033+o(1)) log A when the whole analytic window fits. This is a companion in the longer equidistribution regime to the [shorter off-rail obstruction](https://github.com/eliottcassidy2000/math/blob/ab83d5dcc6e81e28b3ad9c974188585bcb904fe8/research/gilbreath-three-loss-short-interval-forces-off-rail-gaps.md). Neither is a new numerical location cutoff or a wall proof. For a finite input, divide the marked-interval estimate by the number of gaps only after including the endpoint correction. Bounding this one count at much shorter physical lengths is the missing analytic input, not another matching algorithm.

## Linear-time replay for the displayed synchronized cases

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const [W,expN,expC,expT] of [
  [3,2,1,1],[15,8,11,19],[105,48,58,234],
  [1155,480,58,4860],[15015,5760,58,92970],
  [255255,92160,5141,2343375]
]){
  const U=Uint8Array.from({length:W},(_,i)=>+(gcd(i,W)===1));
  const d=(W+1)/2;
  let p=0,m=0,s=0,c=0,n=0;
  for(let i=0;i<W;i++){
    s+=p; n+=U[i]; p+=U[(i-d+W)%W]-U[i];
    if(p>m){m=p;c=(i+1)%W;}
  }
  let check=0;
  for(let i=0;i<W;i++)if(U[i]){
    const x=(i-c+W)%W; check+=(x+d)%W-x;
  }
  if(p!==0||n!==expN||c!==expC||m*W-s!==expT||check!==expT)throw Error(W);
}
```
