# Linear sweep of the complete one-apex Hamilton-count gap

This extends the [one-apex width reduction and Ferrers chart](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md). We keep both ordered shore masks instead of projecting them to a single deficit. They make the chart bimonotone and reduce the exact census from O(N log N) to O(N) arithmetic operations.

## The second monotonicity

Use N=2^r, M=N/2, r≥5, and the two masks x,y∈[0,M), central bit z∈{0,1}. The reduced chart represents the Hamilton count H=2(N²+f_z)+1 for the entire open gap 3N/2<f_z<9N/4. Its function is

    f_z(x,y)=N(x−y)−R(x)+R(y)−xy−J(x)−J(y)
             −z(⌈x/2⌉+⌈y/2⌉),

where R is reversal of r−1 bits and J(2u)=J(u), J(2u+1)=J(u)+⌈u/2⌉. The source proves Δ_x f≥N/8.

For fixed x,z, increment y. At even y, ΔR=N/4 and ΔJ≥0, giving Δ_y f≤−3N/4. At odd y, ΔR<0. The source's increasing mirror register D(y)=⌈y²/2⌉+2J(y) gives −ΔJ≤y/2, since the ceiling-square increment from odd y to y+1 is y. Consequently Δ_y f≤−N+y/2<−3N/4. In either parity the center term is nonincreasing and −xy adds only −x. We thus have opposite monotonicity in the two full masks, not merely in their large-scale approximations.

For any threshold t the first index x with f_z(x,y)>t is nondecreasing in y (taking M if absent); likewise the first index with f_z(x,y)≥t. A threshold seam is therefore a staircase with at most 2M unit moves. For the open gap keep one moving pointer for the lower seam and emit successive x until the upper seam. Each y gives at most six outputs because their spacing is at least N/8 in an open interval of width 3N/4. The pointer advances at most M times in total for each z. Deduplicating attained counts in a bitset takes O(N) space and time. The same sweep yields named witnesses without identifying distinct masks when their counts coincide. The sweep is in arithmetic operations on O(log N)-bit integers.

## Exact census

| r | candidate counts | attained | absent | chart triples | longest absent run | first v in a longest run |
|--:|--:|--:|--:|--:|--:|--:|
| 20 | 786431 | 393514 | 392917 | 638912 | 17 | 2005082 |
| 21 | 1572863 | 786484 | 786379 | 1275363 | 17 | 3322892 |
| 22 | 3145727 | 1572019 | 1573708 | 2552139 | 21 | 7067932 |
| 23 | 6291455 | 3144353 | 3147102 | 5100698 | 23 | 15326899 |
| 24 | 12582911 | 6291755 | 6291156 | 10206632 | 22 | 32114768 |

Checks at r=11,…,20 compare every lower-seam pointer with independent binary search and reproduce the previous census. At r=24 no one-apex tournament, of any size, reaches any of the 22 consecutive odd counts starting at 2(2^48+32,114,768)+1. These are concrete test targets for two-apex constructions. Neither the near-half densities nor the observed longest runs establish an asymptotic, and the exclusions do not apply to arbitrary tournaments.

## Replay (JavaScript)

All integers are exactly representable in this range. The final column in the output is v, not H.

```js
function sweep(r, verify = false) {
  const N = 2**r, M = N/2, L = 3*N/2, U = 9*N/4;
  const R = new Int32Array(M), J = new Int32Array(M);
  for (let x = 1; x < M; x++) {
    const u = x >> 1;
    R[x] = R[u]/2 + (x&1)*M/2;
    J[x] = J[u] + (x&1)*Math.ceil(u/2);
  }
  const seen = new Uint8Array(U-L-1);
  const f = (x, y, z) => N*(x-y)-R[x]+R[y]-x*y-J[x]-J[y]
                        -z*(Math.ceil(x/2)+Math.ceil(y/2));
  let samples = 0;
  for (let z = 0; z <= 1; z++) {
    let x0 = 0;
    for (let y = 0; y < M; y++) {
      while (x0 < M && f(x0,y,z) <= L) x0++;
      if (verify) {
        let a = 0, b = M;
        while (a < b) {
          const m = (a+b) >> 1;
          if (f(m,y,z) <= L) a = m+1;
          else b = m;
        }
        if (a !== x0) throw Error('first index');
      }
      if (x0 === M) break;
      for (let x = x0; x < M; x++) {
        const v = f(x,y,z);
        if (v >= U) break;
        seen[v-L-1] = 1;
        samples++;
      }
    }
  }
  let hit = 0, run = 0, longest = 0, first = 0, start = 0;
  for (let i=0;i<seen.length;i++) {
    if (seen[i]) { hit++; run=0; }
    else {
      if (!run) start=L+i+1;
      if (++run > longest) { longest=run; first=start; }
    }
  }
  return [r,seen.length,hit,seen.length-hit,samples,longest,first];
}
for (let r = 11; r <= 24; r++) console.log(sweep(r, r <= 20));
```
