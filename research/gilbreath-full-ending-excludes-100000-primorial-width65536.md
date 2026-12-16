# Full-ending Pascal seams exceed 100,000 primorials through width 65,536

**Finite exact exclusion.** In the [same two-local-hit, full-ending model](https://github.com/eliottcassidy2000/math/blob/3a579909befeee3002033023370fdeb8e21e7b73/research/gilbreath-full-ending-projective-sieve-excludes-50000-primorial.md), no jointly admissible tape has largest gap ≤100,000P at widths **16,384, 32,768 or 65,536**. Here P is the product of primes at most b+1. The other mask remains alternating and the two first hits are each read from their own seam origin. This is an exclusion, not an attained cap.

| width | first prime above b+1 | pairs after first gate | pairs after all cheap nearby gates | exact letter triples tested |
|---:|---:|---:|---:|---:|
| 16,384 | 16,411 | 64,706,234 | 18,168 | 151,592 |
| 32,768 | 32,771 | 364,239 | 144 | 10,196 |
| 65,536 | 65,539 | 141,014 | 33 | 7,030 |

At width 65,536, a cap of 50,000P leaves just **one** pair after the nearby gates, namely (m,n)=(1,32769), in units of P. Even that pair has 1,117 integer letters to test; none works. At the first wheel p=65539 there is only one common missing residue for its two constant blocks (normalize by P and center at their shared endpoint): the coordinate condition is x+32769y≡0 mod p with 1≤x,y≤2, giving (x,y)=(1,2). Thus there is one candidate position for the alternating block not to cover, not two individually selectable holes.

## Coverage and replay

Two constant blocks of width b force both their gaps to be multiples mP,nP. For p>b+1, set h=p−b−1; if their strides are units, their common hole requires mx+ny≡0 (mod p), with 1≤x,y≤h. Keep the stationary exceptions separately. Generate candidate pairs for the first wheel directly from the short direction list, and apply the same necessary condition on the other cheap nearby wheels with 4h²≤9p. This pruning does not stand in for the final exact test.

Let Q be the precise small-prime divisor of the letter scale, and B=P/(3Q). For last letter 5+3v the scale is K=Q(n−m)B/v. The first hits and positivity force n>2m and 5(n−m)<3mv<8(n−m). The integrality requirement is v|((n−m)B), and the ternary unit requirement is v₃(v)=v₃(n−m). For each resulting triple use one actual seam and test whether any hole of one full block misses both alternating lanes and the other full block. Check all primes through 3b+1; larger primes cannot fill 3b+1 addresses. No probabilistic threshold or heuristic sieve enters the exclusion.

To reproduce, use the function `opt` from the pinned [projective-sieve integer replay](https://github.com/eliottcassidy2000/math/blob/3a579909befeee3002033023370fdeb8e21e7b73/research/gilbreath-full-ending-projective-sieve-excludes-50000-primorial.md#integer-replay), replacing its final rows by the checks below. Hoisting `gates.slice(1)` outside the enumeration changes runtime only.
```js
const tasks = [
 [16384,100000,[64706234,18168,151592]],
 [32768,100000,[364239,144,10196]],
 [65536,100000,[141014,33,7030]],
 [65536,50000,[21477,1,1117]],
];
for (const [b,cap,w] of tasks) {
 const r=opt(b,cap);
 if (r.n!==undefined||String(r.counts)!==String(w)) throw Error(JSON.stringify(r));
}
```
The narrow surviving direction at 65,536 and the larger survivor count at 16,384 explain why width alone does not predict how much work the first sieve saves.

**First-veto audit for the sole pair below 50,000P at width 65,536.** In increasing prime order, 65,539 rejects 833 letters, 65,543 rejects 215 more, 65,551 rejects 54, 65,557 rejects nine, and 65,563 rejects the last six. The counts sum to 1,117. Only these five full wheel tests are needed after the pair filter in this case. The common residue of the full blocks is not itself a sieve certificate for the translated alternating lane.
