# How widely a square-clock exception would have to spread

Let $p\ge7$ be prime. Consider a primitive $p^2$-clock cover by $p+1$ unit speeds at strict threshold $1/(2p)$ containing no full parent. A parent is the signed speed residue modulo $p$. Write $r$ for the number of occupied parents, and call one with at least two speeds heavy. The [square carry moments](SQUARE-MOMENTS.md) and [exact replacement costs](SQUARE.md) give two further constraints.

## A bound depending only on the number of parents

**PROVED with a finite four-winding extremum.** For $r\ge4$ put
$$
         Q=2\left\lceil 1+\frac{6r(r+1)}7\right\rceil .
$$
An exception requires $p\le Q^{r-1}$. In particular a four-parent exception requires $p\le38^3=54{,}872$. The number of parents stays bounded only over a finite, effectively specified range of primes.

Choose a heavy parent, possible since $p+1>r$. Under any common unit dilation let the signed positive parent windings be $a_i\le(p-1)/2$. On the angle circle introduce $R_a(x)=\operatorname{round}(ax)/a\bmod1$. On a chamber of constant rounded numerators, $r+1$ primitive mesh observations force all windings to agree with the heavy one except possibly one singleton. This is the polynomial interpolation lemma in [the carry proof](SQUARE-MOMENTS.md). Distinct rational rounded centers yield distinct modular slopes because $|a_i n_j-a_j n_i|\le(a_i+a_j)/2<p$.

Take any four of these windings including the heavy one. The fraction on which the heavy center agrees with at least two of the other three is at most $5/12$. For a subset $T$ of windings the measure of total agreement is $e(T)=\gcd(T)/\max(T)$, since around each common grid point all must round to it within the finest grid's half-width. With $S$ the set of four and $h$ the heavy winding, the fraction in question is exactly
$$
   \sum_{i\in S\setminus\{h\}} e(S\setminus\{i\})-2e(S).
$$
To prove the sharp maximum, divide by the common gcd. A triple's $e$ is the reciprocal of its largest reduced winding, an integer at least three. If the expression reaches $5/12$, the two smallest denominators among the three terms are at most 7 and 23 respectively, since $3/8<5/12$ and $1/3+2/24=5/12$ before the strictly positive subtraction. The two triples have coprime gcds because their union is $S$. Each has a shared entry with the other, so its gcd divides a reduced entry of the other and is at most the other's reduced maximum. All entries are at most $7\cdot23=161$. The [exact replay](agreement_replay.py) checks the resulting 79,126 candidate primitive quadruples, testing each heavy designation. The maximum is $5/12$, attained for example at $(1,2,4,6)$ with heavy winding 2. This equality pertains to rounded grids.

At least $7/12$ of the circle therefore belongs to chambers with at most $r$ primitive observations. There are at most $\sum_i a_i$ chambers, and each offending chamber has length at most $(r+1)/p$. Thus at every common dilation,
$$
                   \frac{7p}{12}\le(r+1)\sum_i a_i .
$$

It suffices to compress the $r-1$ parents other than the heavy one. If $p>Q^{r-1}$, pigeonhole the $p$ common multiples of their residue vector in $Q^{r-1}$ equal boxes in the unit cube. Subtracting two multiples and taking signed representatives gives a common unit dilation at which all those windings are $<p/Q$. Write $A$ for their largest winding and $c$ for the remaining, heavy one. At $1\le y\le L=\lfloor(p-1)/(2A)\rfloor$, every one of the $r-1$ windings has zero carry. In particular $L\ge Q/2$.

In the first two moment equations only one shift $v=-\operatorname{round}(cy/p)/(cy)\bmod p$ varies on these observations. The repeated digit is the sum of all digits. Its square equals the sum of their squares. Subtraction gives a quadratic in $v$ with leading coefficient $d(1-d)\ne0$, where $2\le d<p$ is the heavy parent's count. Hence there are at most two different values of $v$. At $y=1$ it is zero. The two consecutive integers starting at $\lfloor p/(2c)\rfloor+1$ both lie strictly between $p/(2c)$ and $3p/(2c)$, since $p/c>2$. If they both occurred by $L$ they would give two distinct nonzero values. Consequently $L\le\lfloor p/(2c)\rfloor+1$ and $c\le p/(Q-2)$. This bounds the total winding strictly below $rp/(Q-2)$, contradicting the previous display by the choice of $Q$.

## Occupancies of a pair of parents

**PROVED using Pollard's sumset inequality.** Fix any two occupied parents with counts $a,b$. Let $s=p+1-a-b$ be the number of outside speeds. Let $H$ be the number of relative last-digit shifts actually observed across the primitive base times for these parents. This is precisely the two-parent replacement price $h_g$ at their ratio: normalize one child, and its clock mask meets one child of the second parent for each distinct shift. For every integer $1\le k\le\min(a,b)$,
$$
                 s\ \ge\ (1-1/k)H-(k-1).
$$
In particular two heavy parents require at least $H/2-1$ speeds outside their union. If both counts exceed $\sqrt H$, the outside count is at least $H-2\sqrt H$ (use $k=\lceil\sqrt H\rceil$). Since the [minimum $H$](SQUARE.md) is eventually $1+\lceil(p-1)/4\rceil$, two parent sizes growing at least as fast as $\sqrt p$ leave at least $p/4-O(\sqrt p)$ speeds elsewhere.

In additive digit coordinates the occupied masks of the two parents in any time fiber are translates of fixed subsets $A,B$ of $\mathbb F_p$ of sizes $a,b$. On each of the $H$ observed relative shifts, their intersection has at most one element, since the entire fiber has only one surplus hit. Write $n(z)$ for the representation count of $z$ in $A-B$. Pollard's inequality gives
$$
 k(a+b-k)\le\sum_z\min(k,n(z))\le H+k(p-H).
$$
Here $a+b-k\le p$ and changing the sign convention for shifts only relabels them. Rearranging gives the claimed bound. The near equality at one extra speed is what lets multiple representations be excluded at every observed shift. [Pollard, *A Generalisation of the Theorem of Cauchy and Davenport*](https://doi.org/10.1112/jlms/s2-8.3.460)
