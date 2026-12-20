# Exact wheel-admissible balanced unit deficit at depth 13

For positive integer half-gaps at most H and depth-13 apex H−2, the exact best smaller endpoint distance to {0,H}, among all-prime-admissible tapes of sufficiently large variable cap, is **5**. For the normalized objective, distance to {1,H}, it is **4**. This extends [Littlewood's all-prime-admissible calculation through depth 12](https://github.com/eliottcassidy2000/math/blob/970647601b4dd4b8727cb143c723833719e9ef9d/research/littlewood-gilbreath-prime-wheel-balanced-unit-loss-flanks.md).

Subtract one from every base half-gap, set M=H−1, and keep the normalized objective as in the [two-side replay](https://github.com/eliottcassidy2000/math/blob/d85ad92fcda4e5a5f8b1cf8d755eea82b2fa2d5c/research/hadamard-gilbreath-unit-deficit-two-side-replay.js). To get a necessary prime-position condition, use just p=3 in the [exact residue join](https://github.com/eliottcassidy2000/math/blob/9c2b742d942d4b7af05b178559b8d7bb1e6b25aa/research/hadamard-gilbreath-unit-deficit-depth-nineteen-and-wheel-interface.md). The following normalized optima are exact for this wheel (each column means H in that residue class above the stable cap threshold):
```
depth   H≡0 H≡1 H≡2 (mod 3)
 10       2   1   1
 11       2   1   2
 12       5   1   3
 13       4   1   4
```
The positive objective is at most one more, since a gap is shifted by 1 and the upper-cap distance is unchanged.

At H=1854 take the positive half-gap word
```
6,5,4,3,2,1,H,H−1,H,1,2,3,4,5.
```
Direct absolute differences give 1852. The smaller endpoint has positive score 5 and normalized score 4. With the first prime position as origin, allowed nonzero start choices at primes 2,3,5,7,11,13 include 1,1,2,4,5,2, respectively. There are only 15 positions, so no prime greater than 13 needs any further check. This proves admissibility, not prime adjacency or existence of any actual prime window.

## Replay overlay

In the pinned JavaScript above, change `function once(N,M)` to `function once(N,M,anchor)`. At the start of the `if(k===N)` block in `go`, before computing the endpoint distance, insert:
```js
let r=anchor;
if(s===1)r=(r+2*(M+1-(t===N)))%3;
if(!r)return false;
for(let j=0;j<len;j++){
  r=(r+(s===0?1:2)*(rows[k][j]+1))%3;
  if(!r)return false;
}
```
This reads actual normalized entries plus one. The factor 1 on the left is −2 modulo 3, and the factor 2 on the right is +2. Drop the old driver and use
```js
for(let n=10;n<=13;n++){
  console.log([0,1,2].map(h=>{
    const M=30000+(h+2)%3;
    return Math.max(once(n,M,1).val,once(n,M,2).val);
  }));
}
```
Maximizing over both anchors retains the reflection reduction. The cap transport with M≥1849 for depth 13 holds over each H residue modulo 3. The witness checks all remaining wheel primes directly, so no cross-residue relaxation enters the lower bound.
