# How many adjacent fours can have the same actual winner?

The [chain-rank bound](GILBREATH-CHAIN-RANK.md) forces 2,048 minority sites across stages. A $\{1,4\}$ stage with difference gcd 3 supplies one such site per minority entry, hence at least that many fours. Here is a sharp conversion from a **solid run of fours on one row** to the number of distinct ancestors, provided the indicated earlier row has a small cap.

## Exact merger threshold

**PROVED.** Start with a nonnegative integer word of length $L+T$, all entries at most five, and apply $D v_i=|v_i-v_{i+1}|$ for $T$ steps. Suppose the output is $4^L$, meaning $L$ consecutive fours. At every positive site follow the strictly larger parent. It is unique, and its own value is positive. Count the distinct original positions reached, preserving positions even at equal heights. For
$$
 P=2^{\lfloor\log_2(T+1)\rfloor}
$$
the following statements are sharp.

* Each original position supplies at most $P$ terminal fours.
* The minimum number of distinct origins is $\lceil L/P\rceil$, including when the final block is partial.
* The earliest time when one origin can supply all $L$ sites is $2^{\lceil\log_2 L\rceil}-1$.

The edge observable compares adjacent heights, oriented from larger to smaller. Ties give zero and are never on these backward paths. The ancestors of an ordered list stay weakly ordered, since each backward move is a stay or an increase by one. In particular all descendants of one source within a solid run are consecutive. Counting paths in a linear expansion without the signs of the actual comparisons could miss such mergers.

At one step the inverse of $4^L$ at any cap $4\le C\le7$ is especially simple. It alternates $m,m+4$ in either order for $0\le m\le C-4$. Two same-sign jumps would span eight. The number of literal origins is just the number of high letters in these $L+1$ positions. The theorem says exactly how far this compression can go at caps four and five.

## The dyadic obstruction at a maximum

First assume cap four. A surviving maximum pays nothing along its path, so its entire supporting interval lies in $\{0,4\}$ by the [maximum cut principle](GILBREATH-MAXIMUM-CUTS.md). Directly, reconstruct one row at a time from the differences and the zero sibling on this path. All entries are multiples of four. Taking the union for the solid run covers the entire word. Divide by four. The dynamics becomes $\Delta=1+S$ over $\mathbb F_2$, with $S$ the forward shift. Each terminal bit 1 still has just one parent bit 1.

Consider any $P+1$ consecutive output ones. Look back $P-1$ rows to their length-$2P$ ancestral word $v$. Since $\Delta^{P-1}v$ is constant,
$$
                   0=\Delta^P v=(1+S^P)v.
$$
The two adjacent length-$P$ halves agree. They feed the first and last terminals, whose actual winning paths must therefore choose the same relative position within those halves. They are still exactly $P$ apart after $P-1$ backward steps. Closing the distance needs at least $P$ additional steps, but $T\le2P-2$. Order now excludes a common ancestor of more than $P$ terminals. This argument also holds for a solid binary output from any scaled two-letter word, with the larger letter corresponding to bit 1 in the initial comparison.

**Attainment.** With $P-1$ steps remaining, place ones at $P-1,2P-1,\ldots$ in a length-$L+P-1$ zero word, using zero-based indexing and stopping before the right end. Every length-$P$ window contains exactly one impulse. Its contribution survives because every binomial coefficient of order $P-1$ is odd. Its origin is literal since all other entries in that window are zero. It supplies a block of $P$ outputs except for a possible shorter last block. Thus exactly $\lceil L/P\rceil$ origins occur. To add the remaining $T+1-P$ preceding rows, take any successive binary antiderivatives, each obtained by choosing the first bit and accumulating XOR. Merged paths stay merged. The lower bound prevents further mergers between blocks. Scale by four to finish.

## One extra unit of cap

At cap five there can be a payment. The crucial fact is that **all the payments occur on one common row**. If no earlier row contains an odd value the preceding proof applies. Otherwise let $e$ be the last row containing an odd entry in the joint cone. Row $e+1$ is all even, so row $e$ is entirely odd. Every path up to a terminal four must pay an odd sibling there and can afford at most one in total. Thus all its other siblings are zero, its original height is five, and the step out of row $e$ is $5-1=4$.

By the cap-four proof the whole joint row $e+1$ consists of zeroes and fours. Consequently row $e$ lies in $\{1,5\}$, since it is odd, its jumps are 0 or 4, and at least one jump is 4. Write $D_*=T-e$. From row $e$ normalize the two letters to 0 and 1. Each subsequent difference is four times the XOR evolution.

* If $D_*\ge P-1$, the previous identical-halves proof works on the final $P-1$ steps. Even if these start exactly at $e$, the unique high parent in each unequal pair is still the normalized 1.
* If $D_*< P-1$, the row-$e$ fives from any one original position lie within a single contiguous run of fives. Indeed two such fives are maxima whose original supporting intervals overlap at that position. Their union lies in $\{0,5\}$, so every row-$e$ site between them lies in $\{0,5\}$ as well. All are odd. This run sends at most two fours into row $e+1$, at its boundaries. By the cap-four bound on the whole terminal run, each boundary site supplies at most $2^{\lfloor\log_2 D_*\rfloor}$ terminals in the remaining $D_*-1$ steps. Their sum is at most $P$.

The cap-four construction already attains the bound. The same proof works for every even terminal height $h\ge2$ and starting cap $h+1$, replacing four and five accordingly. This is a use of the [common parity seam](../../../research/gilbreath_cap_three_even_pascal_seam_20261213.md) for actual source counts.

**Boundary at six.** At cap six, if all initial values are even, divide by two and apply the height-two case. If there is a last odd row, the next even row still has cap four and the last odd row is again $\{1,5\}$. The first case above still applies. But the one-run assertion used in the second case can fail. Under literal differencing,
$$
                 (1,1,6,0,1)\longmapsto(0,5,6,1)
                      \longmapsto(5,1,5).
$$
Both fives have source index 2. Even the frozen-distance assertion can fail. At $T=7$, input $(0,1,0,1,0,1,0,5,0,1,2,3,4,5,6,1)$ gives nine fours with origin list $(7,7,7,7,7,7,7,7,14)$. The first and last are seven apart rather than eight. These are failures of intermediate assertions. They leave the unrestricted cap-six capacity question open.

## Applying the result to a positive stage

In a $\{1,4\}$ panel reached after $T$ steps from cap four, distinct runs of fours are separated by at least $T+1$ ones. Otherwise the two endpoint supports touch or overlap, so all intervening values are 0 or 4 by the maximum argument. This is also the [plateau separation](GILBREATH-DYNAMIC-BREAKS.md). Thus the runs have disjoint origins. If their lengths are $L_j$, the number of distinct earlier positions is at least
$$
                      \sum_j\lceil L_j/P\rceil .
$$
At cap five use the solid-run bound individually. Summation there requires disjoint source intervals or another separation argument.

For example 2,048 fours in one such cap-four panel require at least two origins for $T\le2046$, and at least four for $T\le1022$. At $T=2047$ a single impulse can supply an entire solid run of 2,048. If desired, adjoining one input at each end of that impulse construction makes the output $1,4^{2048},1$. Each boundary evolves against drivers 0 or 4, acting on $\{1,3\}$ by identity or interchange. There is a unique choice for each boundary. The rank theorem counts across stages and need not put its whole charge into this one panel. Nor is an arbitrary bounded earlier row known to occur on prime gaps with the specified marks.

## Exact counts under uniform binary lifting

**PROVED, separate counting model.** At cap four the solid run has exactly $2^T$ lifts, one for every choice of initial bits in successive binary antiderivatives. The same count holds for the run flanked by one 1 at each end. Each core extends uniquely, since every boundary step on $[0,4]$ is identity or reflection about 2. Give all lifts equal weight. This makes no probabilistic assertion about primes.

Track two actual ancestors at distance $d>0$ on a current binary row. Their endpoint bits are 1. Let $w$ consist of the $d$ bits from the first mark through the bit just before the second, and write $W(X)=\sum_{j<d}w_jX^j$. Set $a=2^{\nu_2(d)}$. The exact probability of **no change of separation throughout the next $k$ backward steps** is
$$
 \begin{cases}
   2^{\min(k,a)-k}, &(1+X)^{\min(k,a)}\mid W(X),\\
   0,&\text{otherwise}.
 \end{cases}                                                   \tag{1}
$$

To keep the distance fixed the two marked endpoints must choose the same direction. Then the intervening parent bits, read in absolute column coordinates modulo $d$, give a cyclic antiderivative. Indeed the two length-two parent pairs at the endpoints agree, so the segment can be closed periodically. Conversely a cyclic antiderivative specifies a unique choice of full inverse row by prescribing any one parent bit. Periodicity makes the endpoint parent pairs agree. Iterating gives a bijection with cyclic $k$-fold preimages. A common shift of both positions rotates the cyclic presentation without changing the count. In the binary ring modulo $X^d-1$, $\Delta$ is multiplication by $1+X$ up to a unit. The multiplicity of $X+1$ in $X^d-1$ is $a$. The image of the $k$th power therefore imposes the divisibility in (1), with kernel size $2^{\min(k,a)}$. Divide by the $2^k$ choices.

For a solid run and $d=P$ dyadic the word polynomial is $(X+1)^{P-1}$, recovering the $P-1$ forced steps. For adjacent marks the first move is immediate, either merging or separating to two. In the latter case the parent triple is 101, forcing one step at distance two.

**Quantitative consequence.** Under continued uniform lifting, for initial distance $i\ge1$,
$$
 \Pr(\text{still distinct at }T)
        \ll \min\left(1,i\sqrt{\frac{\log(T+2)}{T+1}}\right).
$$
Indeed the two full inverse rows are complements, either both preserving the separation or changing it by opposite units. Hence at actual moves the distance follows the simple symmetric walk absorbed at zero. From (1) the expected number of steps to the next move at $d$ is at most $a+2$, conditionally on any history. Stop at 0 or $m>i$. The chance of reaching $m$ first is $i/m$, and the expected number of visits of the embedded walk to any $d$ before exit is $2\min(i,d)(m-\max(i,d))/m\le2i$. Both formulas follow by solving the linear interpolation recurrence with zero second difference away from the tested state, and a unit visit at that state for the second formula. Thus the expected exit time is at most
$$
       2i\sum_{1\le d<m}(2^{\nu_2(d)}+2)=O(i m\log(2m))
$$
by grouping the valuations. Add $i/m$ to the Markov bound for exit after $T$ and take $m$ of order $\sqrt{(T+1)/\log(T+2)}$ when larger than $i$. In particular the expected number of distinct sources of $L$ consecutive marks is $1+O((L-1)\sqrt{\log(T+2)/(T+1)})$ by ordered ancestry. This estimate concerns uniform inverse choices only.

## Replay

Run `python3 -B gilbreath_solid_mergers.py` here. The [checker](gilbreath_solid_mergers.py) enumerates 26,611 binary lifts for $1\le L\le13$, $0\le T\le10$ and verifies the unique pair of flanks on 315 cores. It also checks all 5,094 cap-five lifts at $1\le L\le7$, $1\le T\le6$, the explicit sharp construction through $T=39$ including partial blocks, and 261,121 stall paths for $1\le d\le9$ and $0\le k\le8$. For adjacent terminal fours and 12 backward steps, the first-merge counts at steps 1 through 12 are

$$
                 2048,\ 0,\ 512,\ 0,\ 128,\ 128,\ 64,\ 64,\ 56,\ 40,\ 38,\ 32.
$$

The other 986 pairs remain distinct. The 2,048 in the first bin is simply half of all 4,096 binary lifts.
