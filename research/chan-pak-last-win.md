# The last win gives every even difference and three exact sevenfold families

**PROVED.** Every positive even integer $2x$ is the change of the ordinary Hamilton path count under **one** arc reversal between two strong tournaments. Each count is at most $8x+11$, and the order is $\log_2 x+O(1)$. The same calculation produces three unbounded families of actual ordinary counts $p,7p$, with no signed normalization and no large multiplier terminal:
$$
 \begin{array}{ll}
 p=897\cdot 2^e+17 & e\ge3,\\
 p=106323\cdot 2^e-883 & e\ge1,\\
 p=116571\cdot 2^e-883 & e\ge1 .
 \end{array}
$$
Here $p$ need not be prime. There are certified prime examples on every line. There is no assertion of infinitely many primes on a line.

The incoming [fixed-difference obstruction](chan-pak-four-letter-quotients.md) bounds the distinct pairs for **one specified difference** across all widths. Here the difference itself is the variable. The [bounded successor algorithm](chan-pak-bounded-flips-for-integer-differences.md) also controls the edits between successive inputs. We allow binary carries of arbitrary length when the input changes. The [common-tail uniqueness theorem](riemann-chan-pak-unique-synchronized-sevenfold-common-tail-ray.md) holds with a single leading 1 in its one-apex grammar. Here two apices are used and the initial binary integers differ between the two realizations.

## 1. Three heights around a common value

Take the [corrected two-apex construction](chan-pak-spliced-independent-apices.md) with a singleton terminal. For $W\ge1$ let the first row be the binary expansion of $W$ followed by one bit $b$. The second row has only its last bit set. Let $a=W\bmod2$ and define
$$
 P(0)=0,\qquad P(2q+j)=P(q)+j(q+(q\bmod2)),\quad
 T(W)=5+9W-a-3P(W).
$$
Put $s=(3W+a)/2$. For the two orientations of the edge between the apices the answers are
$$
 \begin{array}{c|cc}
 b & H_+ & H_-\\\hline
 0 & T(W) & T(W)+2(s-1)\\
 1 & T(W)-2s & T(W).
 \end{array} \tag{1}
$$
Both boards are strong since the first apex beats the first site and the second beats the last. Every chain vertex beats the terminal and the terminal beats both apices.

**Proof.** In the notation of the [Nim collision calculation](chan-pak-six-nim.md), $P$ is the sum over pairs of wins at distance $d$ with weight $2^{d-1}+[d=1]$. Appending a 1 adds exactly the displayed recurrence increment. The three coefficients for the forward edge are
$$
 \big(1-P(W)-W-a-b(W+a+2),\quad 2W+2-P(W)+b(1-W),\quad 2W\big).
$$
For clarity, in $c_1$ the term $eEF$ contributes one and $XYIJ$ vanishes because the sole second-row win cannot be in two gaps. The term $-XIF$ gives $-P(2W+b)$. For $-YIF$ with the second apex last, the middle gap must end at the last site. Allowing its first site earlier gives $W$, and using the last site gives $b$. The opposite order adds a further $b$. The term $-eXEJ$ contributes $-a$ since the final gap must begin at the last site. For $c_2$ the positive terms sum to $2W+b+2$. In $-(X+Y)IJ$ with the second apex last, the final site is alone in gap 2, leaving $-P(W)$ from the earlier sites. With that apex first the middle contains only the last site, giving $-bW$. The quadratic formula gives $c_3=2W$.

On reversing the edge, only the terms involving $e$ change in the sum over both orders. The change in $c_1$ is $a-W$ because the first site of gap 2 may now be any earlier winning site while gap 0 must end at the last site. The $c_2$ change is $2W+b-1$, and $c_3$ stays fixed. Evaluate on the singleton slot counts $(1,2,3)$ to obtain (1).

For any $x\ge1$ divide $x+1=3q+r$ with $0\le r<3$. Set $W=2q+\lfloor r/2\rfloor$, $b=r\bmod2$. Then $H_--H_+=2x$. Since $P(W)\ge0$ and $3W\le2(x+1)$, the larger count is at most $5+9W+2x\le8x+11$. In particular the half differences $23,61,161,427$ are realized by the ordinary pairs
$$ (149,195),\quad(307,429),\quad(911,1233),\quad(1957,2811). $$
These are half differences. For actual count pairs we now synchronize $T$ itself.

## 2. A binary carry criterion for exact counts

Define $R(b)=\sum_{j\ge0} b_j2^{-j-1}$ for bits of $b$ indexed from the right. If $b<2^{k-1}$ and $k\ge1$ then
$$
 P(2^k a+b)=P(a)+P(b)+2^k a R(b).
$$
The separating zero removes every cross-boundary adjacency correction, leaving a product of the two binary sums. Thus, extending $T(0)=5$ for this formula,
$$
 T(2^k a+b)=3a(3-R(b))2^k+T(b)-3P(a). \tag{2}
$$
Two choices $(a,b)$ and $(c,d)$ have heights in ratio seven for every sufficiently large $k$ iff
$$ c(3-R(d))=7a(3-R(b)),\qquad T(d)-3P(c)=7(T(b)-3P(a)). $$
The two equalities are also forced by agreement at two distinct admissible exponents. The first condition controls the slope and the second exactly cancels the integer error. This is where a low-bit match alone would lose information.

| $(a,b)$ | $(c,d)$ | $k$ | lower count |
|---|---|---|---|
| $(13,4)$ | $(92,20)$ | $e+3$ | $897\cdot2^e+17$ |
| $(427,22)$ | $(2989,22)$ | $e+5$ | $106323\cdot2^e-883$ |
| $(427,20)$ | $(2989,20)$ | $e+5$ | $116571\cdot2^e-883$ |

The first line uses $P(13)=8,P(92)=20,P(4)=0,P(20)=2$. Its slope $897=3\cdot13\cdot23$ comes from $R(4)=1/8$, so $3-R(4)=23/8$. Its partner has $92=4\cdot23$ and $3-R(20)=91/32$. The other two lines use $427=7\cdot61$, $2989=7\cdot427$, $P(427)=354$ and $P(2989)=2120$. The two suffixes have the same intercept because $P(22)-P(20)=6$ exactly offsets their distance two in $T$. Their slopes differ because $R(22)-R(20)=1/4$. This is a direct use of both 23 and 61 in the ordinary-count identities.

## 3. Numerically equal targets versus prescribed digits

In the first family the prime 23 never divides the count. The factors 7 and 61 occur exactly at $e\equiv2\bmod3$ and $e\equiv34\bmod60$ respectively. These classes are disjoint. For either prime $p$ the exponent class lifts uniquely modulo $\operatorname{ord}_p(2)p^{j-1}$ at each precision $p^j$, since $2^{\operatorname{ord}_p(2)}-1$ has valuation one. Indeed raising $1+pu$ to the $p^{j-1}$ power gives $1+p^ju\bmod p^{j+1}$, so the next exponent digit acts by a unit. This is the same local mechanism as in [the earlier digit lifts](chan-pak-two-apex-ternary.md), here on an already synchronized pair. In the two families with intercept $-883$ the slopes vanish modulo 7 and 61, and the two cycles of length eleven avoid zero modulo 23.

**FINITE-EXACT.** Prime lower counts include $7193,14369$ in the first family, $849701,54436493$ in the second and $1864253,3729389$ in the third. The [checker](../04-computation/experiments/chan_pak_last_win.py) uses trial division, tests (1) for every half difference through 4096, tests the first 31 binary inputs with independent adjacency DP, and evaluates both actual heights on the three lines through exponent 31 and at 61 and 128. Run `python3 -B 04-computation/experiments/chan_pak_last_win.py`.

The distinction is sharp. The variable-gain theorem covers every integer after subtraction. The synchronized families achieve exact ordinary counts but contain only $O(\log X)$ values up to $X$. The remaining question is whether one can vary the two binary fields in (2) with a target so that both equalities and the specified lower count hold at once. Chan–Pak remains **OPEN**.
