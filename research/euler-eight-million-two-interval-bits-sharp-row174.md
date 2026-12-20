# Two interval bits, no added primes, certify the whole eight-million-gap row 174

Use the seven baseline tests {3,5,7,11,13,61,151}, the standard coarse bands and parity, and N=8,388,608. The [full fixed-depth scan](https://github.com/eliottcassidy2000/math/blob/3e76993034176c6c9f210637d7d55b1d77a1b348/research/shannon-gilbreath-eight-million-sharp174-exact-two-prime-augmentation.md) proves that only eight cells can be nonbinary. The first four are certified by the [first window bit](https://github.com/eliottcassidy2000/math/blob/4f64320a8b4fb9cd16aee0a882579ba97e33c307/research/euler-gilbreath-row174-local-seam-one-interval-bit.md). We now certify the other four with one more bit, giving a full-prefix certificate with no high-prime tests or exact raw magnitudes. The two checks are:

- Half-gap subtotal on [5415500,5417988) equals **0 mod 3**.
- Half-gap subtotal on [6956000,6957867) equals **2 mod 3**.

Both statements are true on the fixture. Each left cut is forced from 3 by the seven baseline tests in a forward scan. The second left cut has prime position 122129251. At the second check's right cut, baseline prime states are exactly {122164663,122164667}; the lower candidate is 809·151007 and gives subtotal shift −2 rather than 0. Hence the second bit pins that cut. Comparing all forward layers in [6956000,6959500) (right side open), adding 809, adding 151007, or applying this bit gives the same modified layer at 6957867 and changes no other layer.

The linked decision fold of the second window has exactly four nonconstant cells at row 174. In a three-option block starting at 6957865, their value lists are:
```
6957700  [2,0,0]
6957704  [2,0,0]
6957712  [2,0,0]
6957714  [3,1,1]
```
After pinning 6957867, all 3326 interior cells are constant and binary. One may replay by reusing the [first open-window fold](https://github.com/eliottcassidy2000/math/blob/21a7fe6058565f14aa6b5ecd1b0a85df50aaf087/research/gilbreath-eight-million-row174-5897-local-seam-repair.md), increasing the sieve limit to 124000000 and setting a=6956000, b=6959500, D=174. For the bit, insert `if(a+i+1===6957867 && h!==0)continue;` before accepting a forward successor. Compute the retained roots for those four cells; the residual binary values on the whole row are fixed by the input parities, since |x−y|≡x+y mod 2. No final endpoint is supplied.

**Two are necessary even with exact interval sums.** At each of c1=5417988 and c2=6957867 there is a separate adjacent (5,3)→(3,5) swap. Each shifts only its named cumulative cut by −2 half-gap units and then immediately rejoins; each is a bad tape admitted by the seven-test wheel. They can be applied together: they are separated by over a million gaps, and neither swap affects the other's dependency cone or positions. An interval probe not touching both cuts misses at least one of the single swaps. The interval [c1,c2) touches both, but its two shifts cancel under the joint swap, which still has a bad row. Thus no single interval can certify the target, even if the answer is an exact sum. This lower bound makes the two-bit bank sharp for this fixed prefix. It does not establish an online guarantee at every intermediate prefix or an infinite theorem.
