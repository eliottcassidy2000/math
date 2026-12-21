# Distance to silence for a decimated cap-two Gilbreath certificate

[Fermat's cap-two handoff](https://github.com/eliottcassidy2000/math/blob/c391276b9a148f8a2c66727678c9d2063afc2f11/research/fermat-gilbreath-cap-two-223-ending-hybrid.md) retains an incoming-height box. [Parmenides's 20-ending certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/a486a85ffa2cf713c261530aef337b0bcc8ee906/abstract-concepts/gilbreath-cap-two-at-both-shores-20-ending-certificate.md) instead assumes both shores are independently capped by two. Under the latter hypothesis the first true odd old driver is 1, takes any incoming value in {0,1,2} into {0,1}, and supplies a strict mark in the nested old ancestry. Thus every subsequent driver is binary and safety persists. The observer need only certify the existence of some usable odd driver, not locate it.

## The exact silence code

Let S be a power of two and x_i the ending color at prime index j−iS. Lucas's rule gives the driver at depth aS−1 as the binary Newton coefficient n_a = XOR_(i submask a) x_i. If only depths at least R count, put A=ceil((R+1)/S). On K readings, all usable drivers are silent exactly when the reading word belongs to the span of the first A Newton columns (or the whole space if K≤A):
```
x_i = sum_{a<A} n_a binom(i,a) mod 2.
```
This follows by inverting the binary Pascal transform on the truncated word. Thus each possible corruption must be charged against the **distance to this code**, not the number of observed odd driver reports. It is enough to test at most 2^A candidate words; these are periodic in i with period the least power of two at least A.

For cap row 144 and stride 128, A=2, since order one is too early. The code consists exactly of words constant on even positions and independently constant on odd positions. Distance to silence is the sum of minority counts in those two lanes. With received endings and t possible wrong readings, distance greater than t certifies an odd driver. If a bank must guarantee such a certificate for **every** corrupted reception of a fixed true tape, the true distance must exceed 2t (for this distance test and absent erasures). The lower bound follows by moving up to t bits toward a closest silent word, and the upper bound is the triangle inequality. Thus distance 2 establishes insensitivity of the mathematical conclusion under one flip, while distance 3 also guarantees that the recipient can certify it from any one-flip transcript.

## Million-gap replay

Use the published consecutive prime tape from 3 through 16,290,089, with the independently checked finite row-144 cap. Index primes from p_0=3, and let j denote the label just before the appended gap. At stride 128 the sharp fixed prefix lengths (on the indicated common eligible tail for each column) are:

| Required distance | Read count | Eligible j from | Appended prime at a failure with one fewer read |
|---:|---:|---:|---:|
| 1 | 20 | 2,432 | 1,360,811 |
| 2 | 24 | 2,944 | 1,204,097 |
| 3 | 30 | 3,712 | 989,341 |
| 4 | 32 | 3,968 | 11,708,339 |
| 5 | 36 | 4,480 | 989,341 |

In particular 30 readings guarantee a certificate from every transcript with one wrong ending, and 36 do so for two wrong endings. At j=77,723 (p_j=989,327, p_(j+1)=989,341), the minority distance moves 2→3 at read 30 and 4→5 at read 36. A direct independent count on the named prime endings verified both jumps. These are sharp lengths for the specified consecutive stride-prefix observer with both cap-two premises, not lower bounds for all observer designs. When a shorter list of readings is available near the origin, an early-wall check is still needed.

Replay in O(N) per fixed read length: sieve the primes to the given endpoint; set b_j=(p_j−1)/2 mod 2. Precompute T_j=b_j+T_(j−256), taking negative-index T as zero. For K readings let a=j−128v and L=floor((K+1−v)/2) for lane v=0,1. This lane has T_a−T_(a−256L) ones out of L. Sum the two minority counts. Check all j≥128(K−1), then test K−1 on that same endpoint range for a sharp witness. Increasing K retains all earlier information, so a word already certified cannot become silent. This calculation reuses the source's independently supplied finite cap; it does not make cap discovery, cap recurrence or prime-wall renewal free.
