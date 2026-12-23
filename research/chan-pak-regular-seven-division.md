# Dividing the regular seven terminal by three fails at an endpoint

**PROVED with a small finite test.** Take the seven-vertex tournament $D$ with outneighbor masks $(104,81,35,70,13,26,52)$, in order from bit zero. Give it arbitrary contacts to two apices. Optionally place **one** fixed ordinary chain site immediately before $D$, beating all of $D$ and with arbitrary apex contacts. Write $F(w)$ for the Hamilton path count with the free four-letter chain $w$ beating this entire terminal.

Suppose at least one vertex of $D$ beats at least one apex. There is **no** replacement terminal of any order, even changing all its contacts and internal arcs, whose response on the same free chain equals
$$
                           F(w)/3+c
$$
for a fixed constant $c$ on every word at any single width $n\ge4$. The same holds with initial guard $33$ followed by $n\ge3$ free sites. The optional inner site on the original board need not be preserved on the replacement board.

This applies to both the gain-six and gain-twelve switches with one guard in the [terminal interpolation theorem](chan-pak-terminal-guard-interpolation.md). By taking converses it also applies with the free chain on the other side of the converse terminal. Thus even a uniform additive repair cannot turn the divisible response into an ordinary replacement by this method. A board chosen separately for each input remains outside the theorem.

## What must be retained

Use the seventeen readings of the [terminal criterion](chan-pak-terminal-guard-interpolation.md#path-readings). The argument there is linear over the rationals, so the replacement must have one third of every reading except $T$. For one chosen apex take the loss mask of size $1\le t\le7$ inside $D$. Retain only

* $h$, the number of full paths without the apices,
* $v$, the number of full paths starting at a loss,
* $w_*$, the number of ordered two-path splits with the first slot ending at a loss, where the second slot may be empty.

On $D$ the readings are $189,27t,261t$. If the extra site has loss bit $a$, it changes these to $189,189a,522t+189a$ by the single-guard formulas. Thus the required readings on the replacement are
$$
           (63,9t,87t)\qquad\text{or}\qquad(63,63a,174t+63a).       \tag{1}
$$

## The two cores of height 63

Path counts multiply over strong components. Since 7 and 21 are impossible by [THM-1370, all-order omissions](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md), the component contributing a factor of seven to $63$ must have count $63$. All others are singletons. By [THM-4744, statement 3](../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md) and its [inventory $P_{63}=2z^8$](../05-knowledge/results/h_spectrum_multiplicities_20261021.md), there are exactly two possible strong cores. The following two have positive counts of paths starting at every site, count 63 and distinct multisets of endpoint weights, so they exhaust the inventory.

| core | outneighbor masks | single-site weights for $w_*$ |
|---|---|---|
| I | 246,252,248,49,224,192,136,8 | 63,74,121,103,220,331,388,509 |
| II | 166,252,248,241,225,192,1,64 | 77,64,89,116,179,344,387,553 |

Both have $K_2=1872$ ordered two-path splits, allowing empty slots. For an ordinal sum $U\to V$, separating the cases where the first slot does or does not meet $V$ gives
$$
 w_*(U\to V)=H(V)w_*(U)+K_2(U)w_*(V).
$$
On a transitive chain of length $l$, the $i$th site numbered from zero has weight $2^i$. Thus with $l$ singleton components on the left, any number on the right and a subset of core losses of weight $b$, the reading must be
$$
               w_*=63x+2^l(b+1872y),\qquad 0\le x<2^l,\quad y\ge0.
$$
The largest requested value in (1) is 1281, forcing $y=0$. All requested weights are nonzero modulo 63, so $b\ne0$. The minimum positive $b$ is at least 63, hence $l\le4$.

**FINITE-EXACT.** For each core subset and $0\le l\le4$ subtract $2^l b$ from each weight in (1), requiring a multiple of 63 in $[0,63(2^l-1)]$. There are only three survivors.

| core | weight | core loss mask | $l$ | actual $v$ |
|---|---:|---:|---:|---:|
| I | 870 | 143 | 0 | 52 |
| II | 759 | 89 | 0 | 17 |
| II | 1281 | 188 | 0 | 37 |

All three weights come from the extra-site case. Its required $v$ is either 0 or 63, excluding each. This proves the obstruction for unbounded replacement order.

The nonempty loss hypothesis is sharp for this method. If both apices beat all of $D$ then $D$ is a final ordinal factor. Replacing it by either height-63 core with the same unanimous contacts divides every count by three exactly, retaining any optional site.

Run `python3 -B 04-computation/experiments/chan_pak_regular_seven_division.py`. The [checker](../04-computation/experiments/chan_pak_regular_seven_division.py) counts paths on subsets by final site and obtains the start counts by reversal. It computes the seven readings, the two core tables and the endpoint survivors using the prior strong inventory for completeness.
