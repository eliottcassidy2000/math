# Prescribed seven-adic carries and simultaneous holes in the 3 to 5 construction

**PROVED, with a finite exact interval calculation.** Let $A>0$ be fixed. For every sufficiently large $X$, take $q=2^u7^k\le(\log X)^A$ with $u,k\ge0$ and any unit residue $a\bmod q$. There are
$$
 \gg_A \frac{X}{q\log X}
$$
distinct primes $p\le X$, $p\equiv a\pmod q$, $p\equiv2\pmod9$, for which **neither $p$ nor $7p$ occurs at either end of either positive-prefix match** in the [two-triangle successor construction](chan-pak-binary-collapse-of-triangle-blocks.md). The entire middle word is unrestricted. In fact for every fixed $\epsilon>0$ there are intervals of length $\asymp_\epsilon X$ in $[1,X]$ on which the missed proportion among primes in the specified progression is at least $1-\epsilon$. In particular imposing Zeckendorf legality, a Nim weight, or further bit constraints cannot repair those misses. One can exclude the [single-flip transitive-host family](chan-pak-natural-count-actions.md) simultaneously since it contributes only $O(\log X)$ heights up to $7X$.

The modulus can prescribe $p\equiv23\bmod 2^u$ and any unit class modulo $7^k$. For $u\ge1$ the first condition sets the low $u-1$ bits of $(p-23)/2$ to zero. By the [sevenfold lift](chan-pak-natural-count-actions.md), specifying the second condition is equivalent to prescribing the first $k$ base-seven digits of its unique inverse parameter $m$ in the $4+6m$ branch. The misses persist for **every** such prescription within the stated size bound.

This separates two restricted ways to search for the exact target. The statement leaves other tournament constructions available and says nothing against Chan–Pak. In particular the [simultaneous almost-prime lower bounds](chan-pak-twelve-count-sieve.md) are compatible with these omissions. Their free field can find suitable values without targeting an individual integer.

## Three short forbidden intervals

Recall the two matching laws with binary prefixes $P,Q$ and guard bits $J,J'$. Write $n=|w|$ for the free length. The first five bits after $P$ on the parent are $0101(1-J)$ and the first five after $Q$ on its reverse complement are $1001(1-J')$. There are $n+10$ bits between the two prefix fields. The lower count $L$ is $2\bmod3$, the upper $L+2$ is $1\bmod3$. Our $p,7p$ can only be lower counts, respectively $2,5\bmod9$.

For the first branch $P=3r,Q=5r$ with $r\ge1$, $I=r\bmod2$ and $J'=J+I$, one has $L\equiv 5-3I-6J\bmod9$. For the second $P=3r+2,Q=5r+3$ with $r\ge0$, $J=1,J'=0$, one has $L\equiv8-3I\bmod9$. This gives exactly the following cases. The last two columns give offsets for the two leading mantissas.

| target | branch | parity of $r$ | $J,J'$ | $a_0$ | $b_0$ |
|---|---|---|---|---:|---:|
| $p$ | first | odd | 0,1 | 11 | 18 |
| $7p$ | first | even | 0,0 | 11 | 19 |
| $7p$ | second | odd | 1,0 | 74 | 115 |

In fact, with $C=4\cdot135\cdot2^{10}$,
$$
 L=\tfrac C4\,2^n(r+\alpha)(r+\beta)+O(r+1+n),\qquad
 \alpha\in[a_0/96,(a_0+1)/96],\quad
 \beta\in[b_0/160,(b_0+1)/160].
$$
Use the [weighted inversion estimate](chan-pak-binary-collapse-of-triangle-blocks.md) $G(b)=\nu(b)\nu(\bar b)2^{-|b|}+O(|b|)$ for ordinary binary value $\nu$ and reverse complement $\bar b$. Indeed, dividing the two values by the powers of two beyond their prefixes gives $3(r+\alpha)$ and $5(r+\beta)$. In the third row the extra prefix units contribute $2\cdot32$ and $3\cdot32$ to the offsets. Both matching laws have $L=9G(b)+O(r+1)$.

Put $z=\sqrt{L/(C2^n)}$. Uniformly in $r$, as $n\to\infty$,
$$
 z=\tfrac12\sqrt{(r+\alpha)(r+\beta)}+o(1).
$$
The error is $O((1+n)2^{-n})$ by subtraction of squares. The fractional part lies for all sufficiently large $n$ in the following union for the indicated lane.
$$
 A_1=[.55676,.56095],\qquad
 A_7=[.05832,.06251]\cup[.87228,.87657].
$$
To see the strict margins, subtract $\lfloor r/2\rfloor$ from the main term. The lower bound is attained on the closed offset box at its left endpoints and the smallest $r$ of the indicated parity, respectively $1,2,1$. Indeed $\sqrt{(r+\alpha)(r+\beta)}-r$ is increasing by the arithmetic-geometric mean inequality. The upper bound uses the arithmetic mean. The checker verifies all six strict comparisons by rational arithmetic.

## A branching rule for avoiding both lanes

Consider a real variable $t$ and impose the following avoidances at each nonnegative integer $i$.
$$
 \{2^i\lambda t\}\notin A_b,\qquad
 (b,\lambda)\in\{(1,1),(1,\sqrt2),(7,\sqrt7/2),(7,\sqrt{14}/2)\}.
$$
Set $H=43/1000$ and $D=4096=2^{12}$. **Every interval of length $H$ contains 256 disjoint closed intervals of length $H/D$ satisfying all four avoidances for $0\le i<12$.** No assumption of independence between the four phases is needed.

Here is the finite proof. For one row put $h=H\lambda$ and consider the left endpoint of the proposed child in coordinates multiplied by $\lambda$. It varies in a window of length $(1-1/D)h$ with arbitrary origin. For each $[a,b']$ in that row's forbidden set and each $0\le i<12$, the bad starts are precisely the intervals
$$
 [(a+j)/2^i-h/D,\ (b'+j)/2^i],\quad j\in\mathbb Z .
$$
Their union is periodic of period one. The following are strict upper bounds for the fraction of the window covered by this union, in the displayed row order.
$$
 181/1000,\qquad166/1000,\qquad286/1000,\qquad302/1000 .
$$
The [exact checker](../04-computation/experiments/chan_pak_carry_placements.py) rounds $h$ up on the $10^{-9}$ grid for the bad widths and window length, down for the normalizing denominator. In two periods merge overlapping intervals. The mass captured by a sliding window is piecewise linear. A maximum occurs when the left edge enters an interval or the right edge leaves one, or at a period endpoint. The code takes all these cases, using only integers and rationals. The union bound leaves more than $(1-.935)(D-1)=266.175$ child lengths of acceptable starts. Averaging over the origin of a grid of spacing just larger than one child length therefore supplies at least 256 disjoint children.

Start on $[1,1+H]$, and iterate after multiplying coordinates by $D$ at each step. At depth $l$, writing $R=D^l$, there are $256^l=R^{2/3}$ disjoint intervals of length $H/R$ satisfying the avoidances through $i=12l-1$. This is a restriction on the real size of the count. A bitwise residue computation alone does not impose it.

## Localizing the large prefixes

Take $Y=C4^s$ with $s$ the largest integer such that $Y(1+H)^2\le X$. Thus $Y\asymp X$. Write $p=Yt^2$ with $t$ in one of the retained intervals and take $R$ a sufficiently large fixed power of $D$. For $L=p$ or $7p$, the quantity $z$ is $2^i\lambda t$ with the following exponents.

| target | $n=2d$ | $n=2d+1$ |
|---|---|---|
| $p$ | $i=s-d$, $\lambda=1$ | $i=s-d-1$, $\lambda=\sqrt2$ |
| $7p$ | $i=s-d+1$, $\lambda=\sqrt7/2$ | $i=s-d$, $\lambda=\sqrt{14}/2$ |

Any $i<12l$ has $n\to\infty$ uniformly since $R$ is at most a fixed power of $\log X$. Nonnegative such $i$ are forbidden by construction. Negative $i$ cannot occur either. For $p$ they give $z\le.5215$ or $z\in[\sqrt2/2,1.043\sqrt2/2]$ or $z\le1.043\sqrt2/4$, incompatible with the minimum $z>.55676$ and its fractional part. For $7p$ one has $z<1$ at negative levels, excluding the even-$r$ branch where $r\ge2$. The odd-$r$ branch would need $z\in[.87228,.87657]$, whereas the maximum for $\sqrt7/2$ is below $.70$ and for $\sqrt{14}/2$ the value is either above $.93$ or below $.49$.

Consequently all remaining representations satisfy $2^n\ll X/R^2$. For a given such $n$, every value in a single retained interval of target heights, of length $O(X/R)$, has
$$
 r=2\sqrt{L/(C2^n)}+O(1).
$$
This last estimate holds for **all** $n$ by the error bound for $L$. Hence at most $O(1+\sqrt{X/2^n}/R)$ prefixes can contribute. Each has only $2^n$ free words. Summing these two geometric series over all allowed lengths gives at most $O(X/R^2)$ candidate targets in the interval, including both lanes. Localizing before summing is essential. A bound over the entire scale would lose a factor of $R$.

## A prime upper bound uniform over the fixed exterior

For a fixed prefix parameter $r$, a fixed match and a fixed free length $n\ge(\log_2 X)/2$, let $w$ range over **all** $2^n$ strings. For $b=1$ or $7$, the number of words with $L=bp$ for a prime $p\asymp X$ in our class modulo $q$ is
$$
 O\left(\frac{2^n}{q\log X}\right). \tag{1}
$$
This bound includes the cost of matching the dyadic residue. The gain $1/(q\log X)$ is what lets us hold the real interval fixed while $X$ tends to infinity.

Here are the details. Put $Y_0=(G-1)/2$, so $L$ is an odd constant plus $18Y_0$. The [inversion expansion](chan-pak-carry-sieve.md) makes $Y_0$ an integer quadratic on the free bits with pair coefficient $-2^{\max(0,d-2)}$ at distance $d$. The exterior changes only the linear and constant terms. Set $q'=bq/\gcd(2,bq)$. The condition $L\equiv ba\bmod bq$ fixes one residue of $Y_0$ modulo $q'$ since $3\nmid bq$. For squarefree $m$ coprime to 42, adding $m\mid L$ fixes one residue modulo $q'm$.

For sufficiently small absolute $\delta>0$, write the fraction of words meeting these combined conditions as
$$
 \frac{1}{q'm}+e_m,\qquad
 \sum_{m\le 2^{\delta n}}|e_m|=o(n^{-B})
$$
for every fixed $B$, summing over the indicated squarefree moduli. To prove this, take any nonconstant Fourier character of $Y_0$ of reduced conductor $2^v d$ dividing $q'm$, with $d$ odd. Then $v=O_A(\log n)$ and $3\nmid d$.

* If $d=1$, take isolated pairs at distance $v+1$ with at least $v+2$ fixed intervening sites between successive pairs. Condition on the other sites. Different pairs have no interaction modulo $2^v$ and within each pair the phase has mixed sign $-1$. The mean of its four values has modulus at most $1/\sqrt2$ even with arbitrary linear twists, by Cauchy–Schwarz. The resulting bound is $2^{-c n/(1+v)}$.
* For $d>1$, let $h=\lceil\log_2 d\rceil$. Apply the two-direction Cauchy–Schwarz argument of [the carry sieve, section 1](chan-pak-carry-sieve.md), separating each group of $h$ lower input bits and $h+1$ test bits by **$v+2$ fixed bits at both interfaces**. Condition on the separators. Cross terms between input and test groups vanish on the dyadic part because their distances exceed $v+1$. The odd part is the original inversion kernel times a unit modulo $d$. To spell out why the extra spacing costs only group count, if $C_i$ is the phase at test position $i$ after differencing in the input bits, $2C_i-C_{i+1}$ inside a test group cancels all lower inputs and retains a unit times $\sum_{j>i+1}\Delta_j 2^{j-i-2}/d$ modulo one. Here $\Delta_j$ is the input difference and the unit includes the factor three. Consecutive such expressions read from high to low are doublings of one residue. The extra spacing multiplies the next higher input group's contribution to that residue by an invertible power of two. Conditional on the higher groups and the independent copy of that input, every residue has mass at most $2/d$. Thus the cited cosine estimate still gives a factor $2^{-c h}$ after averaging that input. Integrate from the lowest group upward, discarding the last test group. For $\delta$ small there are $\gg n/(h+v+1)$ useful groups. The character bound is $2^{-c' n h/(h+v+1)}$.

For Fourier inversion the large odd conductors $d\ge2^{v+1}$ therefore cost exponentially little per modulus, summable by shrinking $\delta$. The remaining conductors are polynomial in $n$, since $2^v\le q'$. There are polynomially many such characters per modulus and their normalized contribution is at most $n^{O_A(1)}2^{-c_A n/\log n}/m$. Its sum is smaller than every inverse power of $n$. This proves the error assertion.

Condition on the residue modulo $q'$. The relative error sum is still smaller than any inverse power since $q'$ is polynomial in $n$. Apply the [fundamental lemma of the combinatorial sieve](https://websites.umich.edu/~lagarias/675notes/Estimate5-2015.pdf) in dimension one with $g(\ell)=1/\ell$ for primes $\ell\nmid42$ as in [the carry sieve, section 2](chan-pak-carry-sieve.md). The proportion surviving exclusion to $2^{\delta n/s_0}$ is $O(1/n)$ for a sufficiently large fixed $s_0$. Only lengths $n\le\log_2 X+O(1)$ arise from $L\asymp X$ by the height estimate. Thus all desired primes survive, with the optional factor seven explicitly omitted, proving (1).

## From local counts to missing primes

In a retained interval, lengths with $2^n<\sqrt X$ contribute at most $O(X^{3/4})$ words by the geometric estimate above. For the rest, (1) and the same estimate give at most $O(X/(R^2 q\log X))$ candidate primes in that interval. This procedure only enlarged the count by keeping every potential word at a compatible prefix, regardless of its precise height.

By [Siegel–Walfisz for logarithmic moduli](https://mathworld.wolfram.com/Siegel-WalfiszTheorem.html), each retained interval contains $\gg X/(Rq\log X)$ primes with the specified residues modulo $9q$. Its length is $\asymp X/R$, and the CRT class is primitive. Taking $R$ a sufficiently large fixed power of $D$ makes the relative number of candidates as small as desired. Even a single retained interval now gives the claimed bound, and the full family supplies $R^{2/3}$ disjoint intervals of this kind.

The obstruction uses exactly the two matched prefix laws. A useful extension would vary the first five bits after the prefixes while retaining the common deletion parent and exact difference two, then test whether those added mantissas block the interval selection.

**Reproduction.** Run `python3 -B 04-computation/experiments/chan_pak_carry_placements.py`. The finite universe consists of the three offset boxes and four sliding-window families at the twelve doubling levels specified above. The unbounded extension uses rescaling, the digit sieve and the stated prime number theorem.
