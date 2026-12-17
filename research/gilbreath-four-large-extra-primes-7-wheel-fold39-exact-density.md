# The last nonbinary row of the four-prime 7# wheel

On the [four-extra-prime 7# wheel](https://github.com/eliottcassidy2000/math/blob/957808dad30be9bea531ba097333c2547a6dcb01/research/gilbreath-four-large-extra-primes-7-wheel-endpoint-span.md), let \(Q\) be the product of the four added primes, each exceeding 202. In the eventual tail, mark an integer start if the fold-39 cell anchored at that surviving site is nonbinary. There are **exactly 96 marked starts modulo \(210Q\)**, all with apex **4**. The least eventual period of these integer-position marks is \(210Q\). This is not a period claim for indexing by survivors, or a claim about actual primes.

The exact local census is:

| Start mod 210 | Deleted offsets from start | Physical span |
|---:|---|---:|
| 89 | 32, 38, 42, 74 | 192 |
| 89 | 32, 38, 42, 78 | 192 |
| 139 | 118, 150, 154, 160 | 192 |
| 139 | 114, 150, 154, 160 | 192 |

Reflection reverses the 192-wide window and swaps the two start classes. A fold-39 nonbinary cell must see all four deletions, by the fold-36 result for three. Each added prime can hit at most one old site in the relevant physical window, so the four added primes must be assigned bijectively to the four offsets. Conversely, every assignment is realized by CRT and gives exactly the specified mask. There are \(4!=24\) distinct residue classes per pattern: two distinct offsets cannot coincide modulo an added prime. Different patterns cannot give the same class, since a class fixes the whole local mask. The density relative to eventual surviving anchors is \(96/(48\prod_q(q-1))=2/\prod_q(q-1)\).

A proper period dividing \(210Q\) would omit some prime \(p\mid210Q\). Invariance under that shift would make the nonempty marked set project onto all of \(\mathbf F_p\), since the shift is nonzero modulo \(p\). But a marked anchor survives the sieve and cannot project to 0. Thus no prime can be omitted.

## Replay from the endpoint-span code

In the linked replay replace H=40 by H=39. Replace the late-cell throw with recording \([j,d,e,f,z,u[z]]\) for each nonbinary cell. The four resulting tuples, in the replay's enumeration order, are
\[
(26,1,1,7,33,4),\quad(26,1,1,8,33,4),\quad
(10,7,1,1,12,4),\quad(9,8,1,1,13,4).
\]
The old starting site index is \(a=j+z-39\), because the cell starts no later than the first affected gap; the endpoint is \(a+44\), since there are 41 surviving and four deleted sites. The deleted indices are \(j+1,j+1+d,j+1+d+e,j+1+d+e+f\). Map indices to physical coordinates by summing the old cyclic gaps with old index 0 at integer 1. The modified prefix check vector is \([438672,198,181,[1,2,0,2,2],40,4]\).
