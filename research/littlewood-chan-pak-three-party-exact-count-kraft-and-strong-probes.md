# Three private arc banks: six output symbols versus one bit

[Euler's fixed-order Kraft model](https://github.com/eliottcassidy2000/math/blob/3439be7e2d5347a04c76ef508ddca9e9e75d2917/research/euler-chan-pak-ordered-communication-kraft-registers.md) publishes the parity of k = sum x_i y_i z_i. The same split inputs give a sharper output-location comparison if the board must publish k exactly, or k modulo L≥2. Private Charlie still needs exactly ceil(log₂ 3^m) total bits before output; unit-vector choices of z distinguish local intersections for every L. The public-output price changes.

Set c(n)=ceil(log₂ n) and use L=∞ for the exact k. Given w=x AND y of weight s, the final sender needs c(min(L,s+1)) bits in the worst case, because all the counts 0 through s are attainable and hence all the indicated residues are possible. Now let a=|x|. The exact minimum depth available to Bob and Charlie is

```
D(a) = c(sum_{s=0}^a binom(a,s) 2^c(min(L,s+1))).
C(m,L) = c(sum_{a=0}^m binom(m,a) 2^D(a)).
```

For necessity Bob's prefixes for distinct w cannot coincide: hold x fixed and separate them using a unit z; Alice's prefixes likewise cannot coincide (set y all ones). Kraft applied first to Bob and then to Alice gives the two formulas; for sufficiency assign the maximal lengths allowed by each cap. At m=5 the costs for L=2,3,4,5,∞ are 9,10,10,11,11. Keeping the answer private costs eight in every case.

For the exact count, dropping both inner roundings in the Kraft weights yields the lower bound log₂(3^m(1+m/3)), using sum_s binom(a,s)(s+1)=2^a(1+a/2). Restoring the roundings multiplies that outer weight by less than four, so the cost is m log₂ 3 + log₂ m + O(1). The parity price is m log₂ 3+O(1). This compares specified outputs, not the cost of revealing both underlying path totals.

## Recover the full overlap using two strong hosts

The [six-vertex gate](https://github.com/eliottcassidy2000/math/blob/deeed8cb69eab7a8b165a855a79a6faa9117fe68/research/euler-chan-pak-three-party-intersection-gate.md) has count list (37,29,29,17,37,33,29,23). Exactly its all-ones input has a factor 23, with valuation one. Order-join the m gates into A. Its exact count h has v23(h)=k. To retrieve it without querying a disconnected host, use A→b→C→A with b a singleton and C a transitive block of t vertices, t=1 or 2. Both hosts are strong. Write f=F2(A). Put g=2^t−2 for the number of nonempty splits of C into two ordered path slots. Because b is visited once, each side of b has at most a C-slot then an A-slot. When neither splits there are three block orders. If only C splits add gh; if only A splits add f−2h; if both split add g(f−2h). Thus H_t=(3−2^t)h+(2^t−1)f, and

```
h = (3H_1 − H_2)/4,   k = v23((3H_1 − H_2)/4).
```

The two strong hosts of sizes 6m+2 and 6m+3 therefore recover the full overlap. This is a measurement construction and a protocol calculation, not a reduction from a missing Chan–Pak count.
