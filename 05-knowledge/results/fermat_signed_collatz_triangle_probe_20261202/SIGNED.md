# Signed Collatz exits from Fermat numbers and a primality certificate

**PROVED.** Start from $1+2^k$, $k\ge1$, and allow both signs in the accelerated odd Collatz map. Stop when the sign costs defined below first reach $k$. The $\operatorname{Fib}_{k+2}$ possible words have exactly $k+1$ distinct integer endpoints. For Fermat inputs of positive index, adjacent levels share exactly one endpoint and nonadjacent levels share none. The overshooting words also give an exact Fermat primality criterion, with a gap of at least $n+3$ in the possible 2-adic valuations for a composite $F_n$.

## Signs and the first exit

For positive odd $x$ set $U_\epsilon(x)=\operatorname{oddpart}(3x+\epsilon)$, $\epsilon\in\{-1,+1\}$, where $\operatorname{oddpart}(y)=y/2^{v_2(y)}$. Fixed minus gives the magnitudes of ordinary $3x+1$ dynamics on negative integers. Its three familiar odd cycles are $(1)$, $(5,7)$ and $(17,25,37,55,41,61,91)$. Under the shortcut convention that divides an odd step by just two and an even step by two, their lengths are instead 1, 3 and 11. In the freely signed system the choice may change at every odd step. No classification of all integer cycles is assumed. [Lagarias, §2.6](https://www.cecm.sfu.ca/organics/papers/lagarias/paper/html/node8-an.shtml)

Give minus cost 1 and plus cost 2. Stop at the first letter for which their cumulative cost is at least $k$. After $j$ letters of cost $s<k$, the actual current odd value is $1+3^j2^{k-s}$. Indeed the two numerators from $1+u2^r$ are $2+3u2^r$ and $4+3u2^r$. If the chosen cost $c<r$, the next value is $1+3u2^{r-c}$. At the stopping step there are two possibilities. For $t$ the number of letters the following are the **complete** endpoint and multiplicity formulas.

| Last step | Endpoint | Possible $t$ | Number of words |
|---|---|---|---:|
| Total cost exactly $k$ | $A_t=\operatorname{oddpart}(3^t+1)$ | $\lceil k/2\rceil\le t\le k$ | $\binom{t}{k-t}$ |
| Total cost $k+1$ | $B_t=3^t+2$ | $\lfloor k/2\rfloor+1\le t\le k$ | $\binom{t-1}{k-t}$ |

For an exact landing the last numerator is $2^c(1+3^t)$. There are $k-t$ plus signs in any order. An overshoot requires a final plus at residual depth one. Then its numerator is $4+2\cdot3^t$, and the prefix is an exact word of cost $k-1$. Exact words of costs $k$ and $k-1$ count compositions into parts 1 and 2, giving $\operatorname{Fib}_{k+1}+\operatorname{Fib}_k$ terminal words in total.

For even $t$, $A_t=(3^t+1)/2$; for odd $t$ the denominator is four. Both lists $A_t,B_t$ increase strictly. Their only common value with positive indices is $A_2=B_1=5$. Indeed an odd $t$ gives $A_t\equiv1\bmod3$ while $B_j\equiv2\bmod3$. For even $t$, equality requires $3^t=2\cdot3^j+3$, impossible by 3-adic valuation unless $j=1$, which gives $t=2$. The index ranges never include this coincidence at a single input $k$. Adding the sizes of the two ranges gives exactly $k+1$ distinct outputs.

## Adjacent Fermat levels and the three known cycles

Write $F_n=1+2^{2^n}$ with $n\ge0$. For $n\ge1$ the exact-time ranges from $F_n$ and $F_{n+1}$ overlap only at $t=2^n$. The overshoot ranges are disjoint, and $B_1$ requires the exceptional level $n=0$. Thus their unique common boundary value $A_{2^n}$ is reached by all minus from $F_n$ and all plus from $F_{n+1}$, both after $2^n$ odd steps. Nonadjacent levels of positive index have disjoint boundary images. At index zero the image is $\{1,5\}$, sharing both with $F_1$ and also sharing 5 with $F_2$. This extends the [fixed-plus Fermat line, THM-4793](../../../01-canon/theorems/THM-4793-the-fermat-line-under-collatz-valuation-two-descent-exact-merge-of-consecutive-lines-and-pepin-as-an-affine-cycle-type.md) and uses the same affine transport principle as the [signed radius construction](../signed_collatz_fermat_farey_transport_20261129/README.md).

The **only Fermat number in any boundary image** over all $k\ge1$ is 5. For $A_t$ with odd $t$, equality to $1+2^m$ would give $3^t-3=2^{m+2}$, impossible modulo three. For even $t$ it would give $3^t-1=2^{m+1}$. Its factors $3^{t/2}-1$ and $3^{t/2}+1$ would be powers of two differing by two, hence 2 and 4. For $B_t=1+2^m$ one needs $3^t+1=2^m$. Even $t>0$ gives valuation one and odd $t$ gives valuation two, leaving $t=1$. This argument also treats all numbers $1+2^m$ with positive $m$ in the target.

At $F_0,F_1,F_2,F_3$ the boundary values belonging to one of the three displayed fixed-minus cycles are respectively $\{1,5\},\{1,5\},\{5,7,41\},\{41,61\}$. From $F_4$ on even the smallest boundary value exceeds 91. Thus 257 is the last Fermat input admitting such a **first-boundary** landing. Subsequent dynamics give a different outcome. Fixed minus from 65,537 first enters the 17-cycle at 61 after 82 odd steps. Likewise $F_5$ and $F_6$ enter that cycle, while $F_7$ reaches 1 after 648 odd steps and $F_9$ reaches 7 after 2,446. These are finite trajectories.

## The overshoot divisibility test

Put $n\ge1$, $m=2^n$, $F=2^m+1$, and $\tau=2^{m-n-1}$. Then
$$
  F\text{ is prime}\quad\Longleftrightarrow\quad
  F\mid B_{u\tau}=3^{u\tau}+2
  \ \text{for some odd }1\le u<2^{n+1}.
$$
One may equivalently allow any positive time $t$ with $v_2(t)=m-n-1$. Each $B_t$ really occurs as a signed boundary endpoint, at the unique Fermat level with $2^{j-1}<t\le2^j$ (level zero when $t=1$). Thus the target modulus and the orbit's starting number need not be the same.

To prove it, the order of 2 modulo $F$ is exactly $2^{n+1}$ since $2^m=-1\bmod F$ and $2m$ is a power of two. The residue $-2=2^{m+1}$ has the same order. If $3^t=-2\bmod F$, taking the 2-parts of multiplicative orders gives
$$
        v_2(\operatorname{ord}_{F}(3))=v_2(t)+n+1 .
$$
The prescribed valuation would force $2^m=F-1$ to divide $\operatorname{ord}_{F}(3)$, impossible for a composite modulus. Conversely, for prime $F\equiv5\bmod12$, quadratic reciprocity makes 3 a nonsquare, and its order is $F-1$ since this is a power of two. In that cyclic group precisely one $t\bmod(F-1)$ has $3^t=-2$, and its 2-adic valuation is the required one. This uses the primitive-root mechanism of [Pépin's test](../fermat_five_pepin_collatz_20261025/PEPIN_COLLATZ.md). The earlier [exact-landing divisibility law](../fermat_landing_points_pepin_20261026.md) uses $3^t=-1$ instead. The overshoot criterion does not decide whether there are further Fermat primes.

For composite $F_n$, $n\ge2$, any overshoot divisibility that does occur satisfies the sharper bound
$$
             v_2(t)\le m-2n-4 .
$$
Indeed each prime divisor $q$ also has $\operatorname{ord}_q(2)=2^{n+1}$. Hence $q=1\bmod8$ and 2 is a quadratic residue at $q$, giving $q=1\bmod 2^{n+2}$. Since $F_n/q$ has at least one prime divisor, $q\le F_n/(2^{n+2}+1)$. In particular $q-1<2^{m-n-2}$. The 2-part of the unit-group exponent at $q^e$ is the 2-part of $q-1$, since $q$ is odd. Taking the maximum over the prime-power components shows $v_2(\operatorname{ord}_{F_n}(3))\le m-n-3$, giving the claimed gap. For $F_5$ and $F_6$ no overshoot time exists at all: the respective divisors $6{,}700{,}417$ and $274{,}177$ admit $3^a=1$ for $a=558{,}368$ and $4{,}896$, whose 2-adic valuations are only five. The order of $-2$ on these divisors has 2-adic valuation six and seven respectively.

| Prime $F_n$ | Smallest overshoot time $t$ with $F_n\mid B_t$ | $v_2(t)$ | Starting Fermat level of that overshoot |
|---:|---:|---:|---:|
| 5 | 1 | 0 | 0 |
| 17 | 6 | 1 | 3 |
| 257 | 176 | 4 | 8 |
| 65,537 | 22,528 | 11 | 15 |

Run `python3 -B signed_check.py` here. The [replay](signed_check.py) enumerates every actual signed first-exit word through depth $k=22$, checks the first eight Fermat image sets, computes the displayed modular times and obstruction residues, and follows the fixed-minus path from each $F_0,\ldots,F_9$ to its first known cycle member.
