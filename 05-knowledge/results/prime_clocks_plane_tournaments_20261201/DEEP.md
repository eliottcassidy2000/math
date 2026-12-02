# One extra speed on every prime cube and above

**PROVED, with 27 finite-exact overlap rows.** Let $p\ge7$ be prime, $k\ge3$ and $N=p^k$. If $p+1$ unit speeds block every primitive numerator at threshold $1/(2p)$, then $p$ of them exhaust the signed lifts of one speed modulo $N/p$. The converse follows by partitioning the primitive clock into the masks of those $p$ children. This holds for arbitrarily large primes already at depth three.

The [earlier eight-speed theorem](../symmetry_growth_fibers_20261201/EIGHT-SPEEDS.md) proves the case $p=7$, the all-prime large-depth result, and the two smaller-prime classifications. It also exhibits a four-speed exception at $3^3$. The previous pair method bounded the rounding error on every shifted line by its largest possible number of interval components. Some short windings on a prime cube meet the bad square on only a few shifts. Counting just the components that occur removes that loss. The argument below works on the physical primitive numerators with their common last digit.

## Inherited pair reduction

A speed's bad mask is the set of units $t\bmod N$ with $\|tw/N\|<1/(2p)$. Signs identify equivalent speeds and times. A parent is a signed unit class modulo $N/p$. Write $I(r)$ for the fraction of primitive times bad for both 1 and $r$. Assume the two speeds have different parents. By the [pair-budget proof](../symmetry_growth_fibers_20261201/EIGHT-SPEEDS.md), it suffices to bound every such $I(r)$ between $L$ and $U$ with
$$
                  (3p-4)L>1/p,\qquad 2U-L<1/p .
$$
Indeed two incomplete parents cannot cover from depth three on. Three or more parents give at least $3p-4$ cross-parent pairs unless one parent has $p-1$ children. In that case its missing child is covered by the two remaining speeds, and the intersection of those two lies inside the missing child. Both tests follow by counting the single double hit in each time fiber.

Choose a shortest nonzero vector in the lattice $y\equiv rx\bmod N$, with the sup norm. Write it $p^e(a,c)$, so $a,c$ are coprime $p$-units. The inherited circular-gap argument gives $p^e q\le\sqrt N$, where $q=\max(|a|,|c|)$. Scaling the speeds by $a$ gives $(a,c+hN/p^e)$ modulo $N$, with $p\nmid h$ if $e>0$. At fixed $t\equiv u\bmod p^e$ the real line is $(az,cz+hu/p^e)$ on the circle, sampled with spacing $p^e/N$. At $e=0$ use $(az,cz)$ sampled on the full clock with the multiples of $p$ removed.

Let $K$ be the continuous unshifted overlap of the two windings $a,c$. The [circle overlap formula](../symmetry_growth_fibers_20261201/LRC-OVERLAP.md) gives the primitive-shift average
$$
 K_{\rm av}=
 \begin{cases}
 K,&e=0,\\
 (1/p-K)/(p-1),&e=1,\\
 1/p^2,&e\ge2 .
 \end{cases}
$$
For different parents this satisfies $L_0\le K_{\rm av}\le U_0$ with $L_0=1/[p(2p-1)]$, $U_0=1/(2p)$. Also $p^2 K$ lies between $1-p/q$ and $1+p/q$: conditioning on the winding of order $q$ puts the other winding on $q$ equally spaced points, between $\lfloor q/p\rfloor$ and $\lceil q/p\rceil$ of which lie in its bad arc. The case of equal absolute windings forces $|a|=|c|=1$ and is excluded at $e=0,1$ by the different-parent hypothesis.

## Count all components before rounding

Put $s=|a|+|c|$. On each shifted line the bad set in $z$ is a union of open intervals. A full uniform mesh of spacing $\Delta$ gives a fraction within $J\Delta$ of its length when there are $J$ intervals. At $e=0$ their number is at most $\lceil s/p\rceil$. The grid counts at $N$ and $N/p$, when combined in the primitive fraction, therefore give error at most $2p\lceil s/p\rceil/[(p-1)N]$.

For $e>0$, write $J_u$ for the number of intersections between individual teeth on the two winding circles at the chosen shift $u$. This bounds the number of components. The differences of the two tooth centers run once through the translated $1/|ac|$ grid by coprimality. Each pair of teeth intersects precisely when the distance of its centers is strictly less than $s/(2p|ac|)$. Their lengths sum to less than one, so a pair contributes at most one interval. Clearing $|ac|p^e$ shows that $J_u$ is the number of integers in
$$
             |n|<\tfrac12 s p^{e-1},
             \qquad n\equiv \pm ahu\pmod {p^e},
$$
with a single fixed sign from the orientation convention. The interval has length less than the period $|ac|p^e$, so this counts the cyclic addresses without duplication. Summing over unit $u$ counts exactly the integers prime to $p$ in that centered interval.

If $e=1$ the sum is at most $s$, giving average $J_u\le s/(p-1)$. If $e\ge2$ the average is exactly $s/p$: the length $s p^{e-1}$ is a multiple of $p$, and if the endpoints are integral they are both multiples of $p$. In particular
$$
 |I(r)-K_{\rm av}|\le
 \begin{cases}
 2p\lceil s/p\rceil/[(p-1)N], & e=0,\\
 sp^e/[(p-1)N], & e>0 .
 \end{cases}                                                    \tag{1}
$$
As $s\le2q$ and $q p^e\le\sqrt N$, a common bound is $E=(4\sqrt N+2p)/[(p-1)N]$.

## Uniform ranges

At $p\ge37$, $k\ge4$ we have $p^2E\le(4+2/p)/(p-1)<1/8$. At $p\ge11$, $k\ge5$ we have $p^2E\le4/[(p-1)\sqrt p]+2/[(p-1)p^2]<1/8$. Taking $L=L_0-1/(8p^2)$ and $U=U_0+1/(8p^2)$ meets both incidence tests. For the first test the needed numerator is $2p^2-13p-4>0$; the second uses $p^2L_0>1/2$.

To include $k=3$ for every $p\ge97$, use (1) before replacing all windings by their largest possible value. We prove
$$
        p^2I(r)\ge3/8,\qquad p^2I(r)\le p/2+1/8 .
$$

* At $e=0$ and $q\le3p$, $\lceil s/p\rceil\le6$, giving scaled error $p^2|I-K|\le12/(p-1)\le1/8$. The bounds on $K$ suffice.
* At $e=0$ and $q>3p$, the lower estimate is
  $$
    p^2 I\ \ge\ 1-p/q-(4q+2p)p^2/[(p-1)N].
  $$
  Its right side is concave in $q$; at $3p$ it is at least $2/3-14/(p-1)>3/8$. At $\sqrt N$ it is at least $1-1/\sqrt p-(4\sqrt p+2)/(p-1)>3/8$. Here $(4\sqrt p+2)/(p-1)$ is decreasing and at $97$ is below $7/16$. The upper estimate is $p^2 I\le1+1/3+7/16<2$.
* At $e>0$ the scaled error is at most $2\sqrt p/(p-1)<5/24$. This settles $e\ge2$, where the scaled continuous mass is one. At $e=1$ the upper estimate is $p/(p-1)+5/24<2$. If $q\le3$ use the sharper error $6/(p-1)$ and $p^2 K_{\rm av}\ge p/[2(p-1)]$. If $q\ge4$, the equally spaced point estimate gives $p^2K_{\rm av}\ge1-1/p-1/q\ge3/4-1/p$. Both lower estimates exceed $3/8$ after subtracting their respective errors.

These constants meet the two incidence tests since $p>12$ and $2(1/8)<3/8$. Together the ranges leave only the cubes of primes $11\le p<97$ and fourth powers of primes $11\le p<37$, plus the previously proved septimal case.

## Exact remaining clocks

**FINITE-EXACT.** Over the 27 remaining $(p,k)$ pairs, the excesses $(3p-4)\min I-1/p$ and $1/p-2\max I+\min I$, measured in counts of signed primitive times, are always strictly positive. The smallest excesses are respectively 3 and 1, both at $11^3$. Here the one-mask size is 55 and the cross-parent intersections range from 2 to 28. The complete per-clock output is regenerated by the [stock Python replay](deep_replay.py).

The replay finds a generator of the cyclic signed unit group and records the bad mask of speed one as a binary word in its exponent. The cyclic autocorrelation gives the exact intersection count for every ratio. An ordinary integer multiplication computes the convolution using a digit base larger than the number of ones, so there is no coefficient carry. It checks all parent ratios, then takes the two extrema on every remaining signed ratio. The same extrema were checked separately using the [integer floor-sum implementation](../symmetry_growth_fibers_20261201/overlap_replay.cpp).

Run from the repository root with `python3 05-knowledge/results/prime_clocks_plane_tournaments_20261201/deep_replay.py`. This proves the asserted result on all prime cubes and above. The depth-two unit clock is a different question.
