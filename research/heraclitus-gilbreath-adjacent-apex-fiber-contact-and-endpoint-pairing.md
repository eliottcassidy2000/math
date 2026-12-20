# The two Gilbreath apex fibers meet at one large-gap input

Keep the frozen ancestry through 80,420,113. Let u,v be the two positive synthetic half-gaps, and let O_h(u), E_h(u) be the sets of v with height h at depths 4,692,519 and 4,692,520 respectively. This extends [Cauchy's reciprocal multiplicity counts](https://github.com/eliottcassidy2000/math/blob/92aecc414c8f8689f83fdf202c598110200db169/research/cauchy-gilbreath-reciprocal-adjacent-apex-multiplicity-spikes.md) from separate sizes to actual overlap of the named final gaps. Write S=2,345,738 and fix any h≥2.

| Condition on u | Exact size of O_h(u) ∩ E_h(u) |
|---|---:|
| u even and 1≤u≤S | 1 |
| u=S+2h | 4,692,520 |
| Every other u | 0 |

In particular neither of the two multiplicity spikes gives any shared input. In the large-gap regime the two enormous shell counts stay fixed, yet they coincide on the entire smaller shell at exactly one u and are disjoint at every other u. This concerns synthetic endpoint inputs, not primes.

## Why the overlap is exact

The last center c is obtained by folding u through the old diagonal, whose total charge is S. It is exactly
```
c = (u−S) mod 2, with remainder 0 or 1, if u≤S;
c = u−S if u≥S.
```
For u at least the charge in the first 174 slots, subtract the prefix; there is no reflection there. If u lies below that prefix charge, its first reflection bounds the residual by the maximum old center, six. The checked binary tail supplies more than six ones and reduces either of these bounded cases to 0 or 1 when u≤S. The parity gives the stated residue. For u≥S all the way through is ordinary subtraction. The [verified collar and diagonal sums](https://github.com/eliottcassidy2000/math/blob/1cd1759336f8bb965b63643b18b76c968a19ef9a/research/weil-gilbreath-two-gap-bands-at-the-even-apex.md) give the inputs to this argument; it does not require a new large scan.

For a v that gives odd-row height h, the even-row result is exactly |h−c|. This equals h iff c=0 or c=2h. In either case the entire O_h(u) lies in E_h(u). Since S is even, the first case is precisely the small even u in the table, for which the exact fiber count is one. The second case is u=S+2h, in the sparse regime u≥S+h+2, including equality for h=2; the verified odd-row shell count there is 4,692,520. This gives every case without identifying individual endpoints at the two spikes.

## The stronger endpoint pairing in the sparse regime

Let m=2,346,260. Index the odd-row moving bands by j=1,…,m. Index the even-row moving bands the same way and call its stationary band 0. Use the [odd band law](https://github.com/eliottcassidy2000/math/blob/1c38d1587388990f2882b3f432fb9d77e3826846/research/cauchy-gilbreath-adjacent-apex-recentered-sharp-height.md) and the [even shell law](https://github.com/eliottcassidy2000/math/blob/e084027cd6931aa776aea6393c8a4b989f651d3c/research/littlewood-gilbreath-even-apex-zero-bands-sharp-threshold.md). Write L,U for their lower and upper endpoints at parity-h sublevel seed h. For every j and every u≥S+h+2,
```
L_odd(j) = U_even(j−1) + δ
U_odd(j) = L_even(j)   − δ
δ = u−S−2h.
```
To verify the first formula, the partial-sum centers at lengths 2j−1 and 2j−2 differ by c_(2j−2). Their radii add to 2h plus the entire old-charge suffix beginning at 2j−2, because their even and odd terms complement one another. Subtract that radius sum from the center difference. The stationary case j=1 is the same identity with the full suffix. The second formula is the identical calculation at adjacent lengths 2j−1 and 2j, taking the suffix beginning at 2j−1. Each exact height-h shell consists of the two outer endpoints of every moving band, and in the even case also the single upper endpoint of band 0. Thus the pairing shifts alternating even endpoints by ±δ to obtain the odd endpoints, leaving out only the largest even endpoint.

At the unique large contact δ=0, the even fiber is literally the odd fiber plus its own largest element. Away from contact the endpoint pairing explains why the [difference of the two sums](https://github.com/eliottcassidy2000/math/blob/297f4b4a792bab4b9248069f164ee9ee1aa01a42/research/heraclitus-gilbreath-adjacent-apex-exact-fiber-moment.md) still equals that same largest even value without there being any common element. Direct enumeration on all 128 seven-charge binary diagonals, seeds h=2 through 7, and penultimate inputs from S+h+2 through S+2h+4 verified 5,760 toy instances of the sparse endpoint equations and contact counts; the actual theorem itself follows from the band relations above.
