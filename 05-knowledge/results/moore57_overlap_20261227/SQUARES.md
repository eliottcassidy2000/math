# A square interval, its full simplex, and fourth-power moments

**PROVED here.** A signed polynomial in fourth powers of the prime labels of one binomial coefficient recovers the exact number of primes between successive squares, up to a final ceiling. Its degree is asymptotically optimal under a specified uniform suppression requirement. The polygonal truncation loses almost all those large prime factors. **OPEN here.** Proving positivity of the signed trace uniformly in the base. This is a reduction of [Legendre's problem](https://arminstraub.com/pub/legendre-riemann), with no unconditional short-interval prime claim.

## Where 32 uses both sides of the prime quartet

In $Q_N$, distinct vertices in $[1,N]$ are adjacent when their sum is a square. For odd $m>1$ put $d=(m^2+3)/4$ and $N=16(d-1)=4(m^2-1)$. The [two-sheet halving rule](../decoder_prime_square_20260925.md#1-an-exact-two-sheet-halving-law) identifies the subgraph on multiples of four with $Q_{m^2-1}$. It carries the perfect matching
$$
 4j\longleftrightarrow 4(m^2-j),\qquad 1\le j\le (m^2-1)/2.
$$
All sums are $(2m)^2$. This works for every odd $m$, including the three [Moore spectral gaps](../moore_degree_condensation_fermat_voltage_20261206/README.md) $3,5,15$ with $N=32,96,896$.

For $m=3$ the two sides are literally $4(3+5)=32$ vertices and matching sum $4(2+7)=36$. The first Hamiltonian cycle occurs at 32. Its unique undirected realization uses all four edges $4$–$32$, $8$–$28$, $12$–$24$, $16$–$20$. The unique cycle at 33 loses the last one, even though the induced graph on the multiples of four is unchanged. See [THM-4851, square-sum prehistory](../../../01-canon/theorems/THM-4851-the-prehistory-of-the-square-sum-numbers-unique-cycles-at-32-and-33-terminal-spectrum-with-the-hole-at-39.md). Scaling preserves the edge predicate, while cycle coverage still depends on the other residues.

## A large prime lost by the two-level truncation

Set $Y=n^2$, $H=2n$, $X=Y+H=(n+1)^2-1$, $n\ge2$. Replace the middle binomial of [Erdős's Bertrand argument](https://math.stanford.edu/~ksound/Math155W10/Bertrand.pdf) by
$$
 B=\binom XH=\sum_{j=1}^H\binom{Y+1}j\binom{H-1}{j-1}.
$$
In the [polygonal/simplex dictionary](../polygonal_pascal_two_level_pairs_quartic_prime_sign_20261208.md) these are weak words of length $H$ on $Y+1$ levels split by their number $j$ of occupied levels. Every prime $Y<p\le X$ divides $B$ exactly once, directly by the factorials. When $p>Y+1$ no individual summand is divisible by $p$. It takes cancellation across levels. Even deleting just the last term loses **every** such prime.

The polygonal truncation $j\le2$ is $P=(Y+1)(2+(2n-1)Y)/2$. The only pairs with $Y+1<p\le X$, $p$ prime and $p\mid P$, are $(n,p)=(2,7),(4,19)$. Indeed, writing $p=Y+h$ gives $(2n-1)h-2=kp$ with $1\le k\le3$ since $2\le h\le2n$. Thus $(2n-1-k)h=kn^2+2$, whence $2n-1-k$ divides $k(k+1)^2+8$. The latter is at most 56, forcing $n\le30$. The [finite check](check_squares.out) gives the two exceptions. At $p=Y+1$ the first factor already suffices. These distinctions concern the prime divisors of the counts, not whether the count and its parameters could encode the same input.

## Exact prime count from a signed fourth-power trace

Let $n\ge65536$, $\ell=\lceil\log_2 X\rceil$ and let $D$ be the least even integer at least 4 with
$$
 (D!)^4\ge32D^2 n\ell .
$$
Then $n\ge1024D^2$. Indeed the largest even $d\le\sqrt{n/1024}$ is at least 8, $n<1024(d+2)^2$ and $\ell\le6d$ by $1024(d+2)^2+1\le 2^{3d}$. Now $(d!)^4\ge196608\,d^3(d+2)^2$ starting at 8 and continuing by ratios, so $d$ qualifies.

Use alternating endpoints $c_j=X$ for even $j$ and $Y$ for odd $j$. Define
$$
 W(p)=\prod_{j=2}^{D}\frac{(jp)^4-c_j^4}{(jX)^4-c_j^4},
 \quad \alpha=\sum_{j=2}^{D}\frac{(jX)^4}{(jX)^4-c_j^4},
 \quad V(p)=W(p)\big(1+\alpha(1-(p/X)^4)\big).
$$
Let $T$ be diagonal with the prime $p$ repeated $v_p(B)$ times. Then
$$
 \boxed{\quad 0\le \pi(X)-\pi(Y)-\operatorname{tr} V(T)<3/10.\quad}
$$
In particular the ceiling of the trace gives the exact count. Only the moments $\sum_p v_p(B)p^{4i}$ for $0\le i\le D$ enter. These are diagonal powers of the same label. Independent labels on different factors would give different moments.

**Why the leading interval survives.** For $p>H$ one has $p^2>X$, so $v_p(B)=1$ precisely if $Y<jp\le X$ for one positive integer $j$, and zero otherwise. For $j=1$ put $\delta=1-(p/X)^4\le8/n$. Then $W(p)$ is a product of $1-a_i\delta$ with $a_i=(iX)^4/((iX)^4-c_i^4)\le16/15$. Writing $u=\alpha\delta\le9D/n$, the bounds $1-u\le W(p)\le e^{-u}$ give $1-u^2\le V(p)\le1$. Only the $n$ odd integers in the interval can be prime. Thus the total loss there is at most $81D^2/n\le81/1024$. The linear correction in $\delta$ removes the first-order error.

**Why other factors have one sign.** If $2\le j\le D$, then $Y/j>H$. The factors of $W$ indexed below $j$ are negative and the ones above it are positive, since $DY>(D-1)X$ holds by $D\le n/20$. The $j$th factor is nonpositive for even $j$ and positive for odd $j$, so $V(p)\le0$. Its own absolute factor is at most $8/(15n)$ by $X^4-Y^4\le8X^4/n$. Every other factor has absolute value at most $1/15$, using $p\le X/2$ and $\max(1,(i/2)^4)/(i^4-1)\le1/15$. The correction is at most $1+\alpha\le2D$. Each of the $H$ integers in the interval has at most one prime factor $>H$ because $H^2>X$. The absolute cost of these bands is at most $32D/15^{D-1}\le128/3375$.

**Why the tail is small.** All remaining primes in $B$ satisfy $p\le X/(D+1)$, including those at most $H$. Since $(D+1)Y>DX$, every numerator is negative, and there are $D-1$ of them. Thus $V(p)\le0$ with
$$
 |V(p)|\le 2D\prod_{i=2}^D (i^4-1)^{-1}\le 2D^2/(D!)^4,
$$
using $i^4-1\ge(i-1)i^3$. As $\sum v_p(B)\le\log_2 B\le 2n\ell$, the tail costs at most $1/8$. The three losses sum to less than $3/10$.


## Why the moment depth is the right order

By $\log D!=D\log D+O(D)$ and minimality among even degrees,
$$
 D=(1+o(1))\frac{\log n}{4\log\log n}.
$$
This order and constant are forced for the following **uniform** problem. Normalize $V(p)=R((p/X)^4)$, $R(1)=1$ and demand $|R(j^{-4})|\le1/n$ for every integer $j\ge2$. The displayed estimates meet this requirement at the real test points $p=X/j$. For any such polynomial of degree $d$ interpolate at $j^{-4}$ for $2\le j\le d+2$. The absolute Lagrange weight at 1 is
$$
 j^{4d}\prod_{k\ne j}\frac{k^4-1}{|k^4-j^4|}
 \le j^{4d}\prod_{k\ne j}\frac{k}{|k-j|}
 = j^{4d}(j-1)\binom{d+2}j.
$$
Thus $n\le(d+2)^{4d}(d+1)2^{d+2}$ and $d\ge(1-o(1))\log n/(4\log\log n)$. In particular **one fixed fourth moment** cannot uniformly screen all these bands. A lower bound for this uniform problem need not hold for tests using just the prime labels actually present or other arithmetic data. The [quartic interpolation mesh](../rh_quartic_mesh_nine_fourths_parity_20261208.md) concerns integrated prime signs, a different use of fourth powers. The same filter idea works with other fixed exponents by changing the degree and constants.

## What a tensor-line argument would have to prove

Let $C$ be a positive integer clearing all coefficients of $V$, $e_p=Cv_p(B)V(p)$, and form the rank-one real lattice with its standard metric
$$
 \mathcal L_n=\bigotimes_p (p\mathbf Z)^{\otimes e_p},
$$
using the metric dual for a negative exponent. Its log covolume divided by $C$ is exactly $\sum_p v_p(B)V(p)\log p$. This is **positive iff the interval has a prime**. In the empty case every term is nonpositive. With a prime, even just one contributes at least $(1-81/1024)\log Y$ while the entire adverse side costs at most $(1/8+128/3375)\log X$. Here $\log Y>\frac12\log X$. Consequently a proof of positive log covolume for all $n\ge65536$ would settle the remaining Legendre problem. It would require a uniform inequality. Linear or algebraic independence of prime logs controls equality and polynomial relations without selecting this sign. This rank-one construction uses no unproved transcendence statement. The trace itself still requires arithmetic information on the actual factors of $B$.

**FINITE-EXACT.** Run `python3 -B check_squares.py` for [the receipt](check_squares.out). It checks both listed cycles against the matching, the polygonal exceptions up to 30, and a prime for every $1\le n<65536$ by trial division. It also computes the signed trace from the moments using exact rational arithmetic at $n=65536,99991,250000$. These recover 5862, 8750, 20099 primes, respectively. The finite checks do not give the missing uniform sign.

