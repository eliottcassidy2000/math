# Two named prime residues distinguish all four best twelve-endpoint repair classes

Take the four twelve-endpoint classes from the [optimal four-class union](https://github.com/eliottcassidy2000/math/blob/2820a6f4068a3b71c7e917f3fe215dbbad5f7a04/research/gilbreath-shift-thirty-optimal-union-of-repair-progressions.md). A separator is a set of queried prime residues that distinguishes the unknown class, **promised to belong to this union**. A prime left free in one class cannot distinguish it from a second class on that coordinate; only shared, different pinned residues count.

The ordered excluded half-offset residues at primes **(23,31)** are
```
(14,20), (14,16), (14,3), (2,20).
```
They distinguish all four classes. This pair is unique among minimum-size fixed menus. It also minimizes the product of queried primes (**713**) and the product of their endpoint-conditioned legal-class counts (**280**) among all such fixed menus, not just two-coordinate menus. The fixed comparison fails at one prime because the first/sibling pair disagrees only at 31 and 37, whereas the first/fourth pair disagrees only at 23. Consequently **23 is mandatory**, and the sibling pair forces 31 or 37; the 31 choice is cheaper for both prices and already covers the remaining distinctions.

Under the normalized distribution on the optimal union, querying 31 first is enough to stop when its answer is 16 or 3. Its remaining output 20 is separated by 23. Let (C) be the best single-class cost and (29C/27) the next tier. The probability of output 20 is exactly one half: it contains one class from each tier, and so does its complement. Thus this schedule has mean **3/2** residue reads. It is optimal: every prime pinned in all four classes has at most two singleton outputs (verify the six shared prime columns); the only prime with two singleton outputs comprising one of each tier is 31. More directly, the common pinned columns are 5,11,13,17,19,23,29,31,131; 17,23,29 each distinguish just one member and 31 distinguishes two. Prime 37 is pinned only in the two best, and prime 41 only in the two next, so neither can certify any class after one reply on the union. Any other query is free in all four. This bounds the best possible early-stop mass by one half.

The classification is a small marked-readout example: two *physical* residue reports recover the class conditional on union membership, while the globally optimal prime search still needs endpoint and interior primality tests. No arithmetic outcome is inferred from the separator alone.
