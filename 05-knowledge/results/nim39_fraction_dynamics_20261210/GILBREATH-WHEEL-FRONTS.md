# Two Sierpiński triangles, their first collision and a prime that pays nothing

**PROVED** for exact cyclic wheels, with a separate **FINITE-EXACT** local theorem on actual prime paths. The [two-extra-prime calculation](../../../research/gilbreath-two-large-extra-primes-exact-transfer-and-small-wheel-obstruction.md) exhibits a surviving extreme on the wheel of 3 with two large primes added. Here the whole nonbinary set can be read until the first two interactions. The prime that first obstructs that pattern in a genuine prime block is 5. It forces new omissions, yet the winner can pay zero.

**Conventions.** Order odd integers coprime to the odd squarefree modulus, periodically on the whole line. In units of half the ordinary spacing their positions are the units modulo the modulus up to translation. Thus every skipped odd integer has a divisor from the wheel and every unskipped one is protected against the same primes. Write $g$ for the cyclic half-gap word and $Dg(i)=|g(i+1)-g(i)|$. Row zero is $g$. A hot cell has value at least two.

In the [78,557 cover calculation](../../../research/sierpinski-78557-exact-arithmetic-rule90-shadow-fiber.md) the arithmetic phases survive separately from their joint XOR. Here too we keep the name of each sieving prime. The two possible assignments of two adjacent holes to two prime divisors give the two sources. XOR describes the hot set only until other deletions reach those sources.

## Exact wheels

Take primes $17\le q<r$ and modulus $3qr$. Put $T=2\lfloor q/3\rfloor$, $B_t=2^{1+\operatorname{popcount}(t)}$. There are exactly two sites $a$ with $g(a)=5$. For every $3\le t<T$ the hot cells per period are precisely

$$
     (t,a-j),\qquad j\subseteq t,
$$

for those two $a$, with binary submask inclusion. These lists are disjoint, every such height is 3, and their total size is $B_t$. In particular through $t=2^b-1<T$, $b\ge2$, the total over rows starting at three is $2(3^b-5)$. Each binary digit has three choices in $(t,j)$.

At the next two times all hot heights are 2 or 3. Their exact counts are

| Condition | Threes at $T$ | Twos at $T$ | Threes at $T+1$ | Twos at $T+1$ |
|---|---:|---:|---:|---:|
| $r=q+2$ | $B_T-2$ | 0 | $B_{T+1}-4$ | 0 |
| $r=q+4$ | $B_T-2$ | 2 | $B_{T+1}-4$ | 4 |
| $r>q+4$ | $B_T-2$ | 2 | $B_{T+1}-4$ | 2 |

Thus the first interaction distinguishes twins. The next one detects distance four. The calculation counts the entire wheel, including interactions across its cyclic seam.

### Two sources and no others

Old gaps after sieving at 3 alternate 1 and 2. In any stretch of six old gaps each of $q,r$ removes at most one vertex, since the span is 9. This suffices to classify every row-three window. With one deletion the merged gap is 3, and the first row lies in $\{1,2\}$. With two separated deletions two such merged gaps occur. Again the first row is binary after subtracting 1, except when the two merged gaps touch. In that case the local first row is $\ldots,1,1,0,2,1,\ldots$ up to reflection. The next two rows have local patterns $0,1,2,1,0$ and $1,1,1,1$ against zero backgrounds. We can extend any of these local comparisons with untouched alternating gaps outside the observed block.

Two consecutive deletions replace either $1,2,1$ by 4 or $2,1,2$ by 5. In the first case the first row differs from constant 1 by two consecutive ones. In the second it differs by two consecutive threes. Consequently the second row for the latter isolated pattern has threes at $a-2,a$ and zero elsewhere. Subsequent rows follow Pascal modulo two scaled by 3. This proves the classification at time three. No later hot cell can come from outside the descendant intervals of these two sources, since $\{0,1\}$ is closed.

For the second type, call the old left endpoint $x\equiv2\pmod3$. The deleted sites are $x+2,x+3$ and the new right endpoint is $x+5$. The two assignments to $q,r$ give unique starts modulo $3qr$ by CRT, with endpoints automatically retained. These are all the sources.

### Price of first contact

Use gap coordinates with one source at zero. In row one the two entries at $-1,0$ are 4. To their right the values at $1,\ldots,T-2$ are 1. On one of the two sources the next pair, at $T-1,T$, is

$$
  (4,4)\quad(r=q+2),\qquad (2,2)\quad(r=q+4),\qquad (2,1)\quad(r>q+4).
$$

On the other source it is $(1,1)$. Reflection gives the identical test to the left, switching the sources.

Here is the index calculation. Going right from an omitted mark, the next omitted old unit for the same prime $p$ is obtained by adding $p$ if the result is a unit mod 3, and $2p$ otherwise. The first option applies at $x+2$ for $p\equiv1$ and at $x+3$ for $p\equiv2$ modulo 3. Exactly one source gets that option for $q$. In its absence the doubled distance is beyond the inspected pairs, and $r$ either doubles too or has $2\lfloor r/3\rfloor\ge T+2$.

If $q=3m+1$, the next omitted unit is $x+3m+3$. It merges gaps $1,2$ at new slot $2m-1$. The next gaps are $1,2$, except that $r=q+4$ merges $2,1$ at slot $2m+1$. This gives $(2,1)$ or $(2,2)$. If $q=3m+2$, the next omitted unit is $x+3m+5$. It merges $2,1$ at slot $2m$, giving $(2,1)$, except that $r=q+2$ omits the very next old unit as well. Then slot $2m$ itself becomes a second 5. These statements also show the sources are separated in either direction by at least $T$, with equality only across the indicated twin interval. In the other cases both distances exceed $T+1$, as a second source at distance $T+1$ would already put a 4 in the inspected row-one pair.

Until time $T-1$ all windows reading either 4 see exactly the isolated pattern. This proves the submask formula by the binomial theorem over the binary field. At time $T$ the only affected cells are the two facing corners. In the twin case these coincide and cancel, since the input row-one window is symmetric with equal ends 4 and interior ones. Otherwise the corner sees $4,1,\ldots,1,2$, so the result is $|3-1|=2$. At time $T+1$ each adjacent inward cell also becomes 2, since at time $T$ its old value was zero by evenness of $T$. The outward corner reads against the value of $D^{T-1}$ on $1^{T-2},2,b$, where $b$ is 1 or 2. After one step this is zeros followed by $1,|2-b|$. Since $T-2$ is even the read is $|2-b|$. The new outward height is therefore 1 or 2 respectively. In the twin case both adjacent inward cells read zero against the canceled center. All other hot entries evolve as before. This proves the table.

## What 5 forces on a genuine winner

Take a block of consecutive primes all above 7. Count as holes the omitted odd integers coprime to 3 between its endpoints. The following bounds concern the specified local block only.

* At depth five with at most two holes a hot cell requires the ordinary prime offsets
  $A=(0,2,12,14,18,20,24)$ or their reflection. Its height is 3. Both orientations occur, starting at 3,153,569 and 1,155,607 respectively.
* At depth six any hot cell needs at least **three** holes. Height at least three needs at least **four**. With exactly three holes the only hot block up to reflection has offsets $(0,2,8,12,14,18,20,30)$ and height 2, realized from 5,639. With four holes the height-three and height-four possibilities up to reflection are $(0,12,14,18,20,24,30,32)$ and $(0,2,6,20,24,26,30,32)$, realized from 45,002,579 and 10,627,007.
* A later hot winner inherits the corresponding bound on its own seven-gap row-six ancestor whenever that ancestor lies above 7. The winning parent is the larger parent, so heights can only decrease along the forward path.

For the two-hole obstruction use the isolated classification above. A hot depth-six block would have to be a 5 with alternating neighbors starting with 1 on each side. Each of its seven possible placements covers all classes modulo 5 in the prime offsets. At depth five only placements 1 and 4 counting from zero survive both the submask and the mod-5 test. For the remaining finite classification start from each phase of the alternating gaps, take $7+d$ gaps and omit exactly $d$ internal marks, $0\le d\le4$. Reject full residue occupancy at 5 or 7. All examples were checked by trial division throughout their closed intervals.

### The one unpaid continuation

Orient the depth-five block as $A$. If its same winner survives above one for one more step, the entire extension lying above 7, the only possibilities are

| Added ordinary offset relative to $A$ | Payment | Height after extension | Actual leftmost prime |
|---:|---:|---:|---:|
| $-16$ | 0 | 3 | 18,540,463 |
| $-18$ | 1 | 2 | 57,721,211 |
| $38$ | 1 | 2 | 5,436,269 |

Reflection gives the reversed cases. To see completeness, the rejected sibling is the fold of the new half-gap $y$ against the exposed edge of the five retained old half-gaps. Its value is at least $y$ minus the sum of that edge. The sums are 8 on the left and 6 on the right. Since the payment is at most one, test $1\le y\le9$ or $1\le y\le7$ respectively. Sieve at 3, 5, 7 and evaluate the sibling directly. The unpaid jump from two to six holes is real. Counting newly forced holes as payments fails even when the winning source and orientation are fixed. The unresolved step is controlling repeated such jumps along a path from the prime-3 wall.

**Reproduction.** Run `python3 -B gilbreath_wheel_fronts.py` here. The [checker](gilbreath_wheel_fronts.py) covers every pair of primes $17\le q<r\le 73$ through $T+1$, the short deletion and extension tests, and all displayed consecutive-prime witnesses.
