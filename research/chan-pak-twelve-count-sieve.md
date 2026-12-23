# Twelve simultaneous almost-prime Hamilton counts on a Fibonacci language

**PROVED.** Use the [five-contact realization, section 4](chan-pak-berggren-children-and-five-chords.md) with its ordinary binary word $U$ and inversion cost $F$. Let $\mathcal H(U)$ consist of the eight counts of the tree states and
$$
 A=53+44U+9F(U),\quad P=65+54U+11F(U),\quad
 B=131+142U+23F(U),\quad B+2.
$$
The same construction also supplies ordinary counts $7A,7P$. The last two members of $\mathcal H$ are related by one arc reversal. Set $\phi=(1+\sqrt5)/2$.

1. At every sufficiently large binary width $n$ there are $\gg\phi^n/n^{12}$ words $U$ starting in 1, ending in 00, without adjacent ones, with $4\mid F(U)$, for which **every prime divisor of every member** of $\mathcal H(U)$ exceeds $2^{cn}$ for some absolute $c>0$. All joint outputs are distinct since $9P-11A=2U+2$.
2. For any fixed $0<\epsilon<1/2$, on **each** side of every sufficiently large real $X$, within $X^{1/2+\epsilon}$, there are
$$\gg_\epsilon X^{\epsilon\log_2\phi}/(\log X)^{12}$$
**distinct** $P$ with all twelve heights free of prime factors up to $X^{c_\epsilon}$ for some $c_\epsilon>0$. Here the free middle obeys the Fibonacci rule, the high prefix is arbitrary and the low suffix consists of zeros. Again $4\mid U,F(U)$.

Consequently all twelve numbers have a bounded number of prime factors counted with multiplicity, and both septuples have exactly one factor seven. All eight Boolean tree readings remain correct modulo four. The claims concern simultaneous almost primes. For an assigned prime $p$ the equations $P=p$ or $A=p$ remain **OPEN** in general even if one allows other constructions and drops all the extra conditions.

## 1. Keeping the address distribution in the main term

Take $U$ of the form `D 0 x 0...0` with fixed high prefix $D$, a uniform length-$L$ word $x$ with no adjacent ones (leading zeros allowed), and $k\ge2$ final zeros. Write $u$ for the negative pair-of-ones statistic in [the neighboring-fiber proof](chan-pak-neighboring-fibers.md). Its recursion is
$$u(0)=0,\qquad u(2t+i)=u(t)-i\lceil t/2\rceil.$$
By induction $F(U)=U-(U\bmod2)+2u(U)$. The final zeros multiply the address by $2^k$ and leave $u$ unchanged.

For odd $q\le2^{\delta L}$ there are absolute $\delta,\gamma>0$ such that uniformly in the prefix, suffix and residues
$$
 \Pr[U=r\bmod q,\ F(U)=t\bmod q,\ 4\mid F(U)]
 =\frac{\Pr[U=r\bmod q]}{2q}+O(2^{-\gamma L}). \tag{1}
$$
Indeed at a specified address the two cost tests amount to specifying $u\bmod 2q$. Apply the mixed-conductor character bound in [Simultaneous construction](chan-pak-neighboring-fibers.md) to every nonconstant Fourier character of $u\bmod 2q$, retaining the address indicator. Here are the uniformity details. With the zero separator the initial state is fixed, and the free segment has no constraints except internal legality. The operator norm estimates there permit any initial state. The small pure dyadic estimate allows arbitrary linear phases in the free bits, including those from the prefix. One can also condition on the first free bit and use the estimates on the remaining segments. Invert the fixed terminal multiplication modulo $q$ before applying the estimate. To use the stated bound $1/(2N^2)$ per terminal address take $N$ an even multiple of $q$ in $[2^{2\delta L},2^{2\delta L+1}]$ with $\delta$ small enough that $L-1\ge C\log(2N)$. Lift the character and sum over $N/q$ final addresses. Fourier inversion gives (1). In particular we have made no uniformity assumption on $U$ alone at growing moduli.

## 2. Padding the forbidden sets

Freeze $(U,F(U))$ at the following residues, and impose $4\mid F(U)$.

| prime | 3 | 5 | 7 | 11 | 23 | 101 |
|---|---|---|---|---|---|---|
| residue | $(1,1)$ | $(0,1)$ | $(0,2)$ | $(0,2)$ | $(0,0)$ | $(1,0)$ |

All twelve heights are units there by substitution. Let $Q$ be the product of these six primes. The combined restriction has positive probability bounded below independently of $D,k,L$ for $L$ sufficiently large. For the address alone reserve a **constant** terminal field of $x$ with a leading zero and $Q-1$ nonadjacent places spaced $2\operatorname{ord}_Q(2)$ apart. Their increments modulo $Q$ are identical units even after the suffix. For any earlier legal digits fill an initial segment of these places with ones and leave all other field bits zero to obtain the required address. This costs a fixed factor. Now use (1) at $Q$.

For every odd prime $p\nmid Q$ and every $r\bmod p$, each form prescribes one forbidden value of $F\bmod p$ at $U=r$. Indeed the cost coefficients are $101,9,11,23$, all units. Pad the union of the forbidden values by the smallest unused residues to have **exactly twelve** elements, possible since $p\ge13$. Denote this larger bad set by $S_p(r)$. These artificial exclusions can only decrease the sifted count.

Condition on the frozen tests. For squarefree $d$ prime to $2Q$, the conditional probability of $F(U)\in S_p(U)$ modulo all $p\mid d$ is
$$
 \prod_{p\mid d}\frac{12}{p}+O_Q(d^2 2^{-\gamma L})\qquad (Qd\le2^{\delta L}).
$$
At each address modulo $Qd$ lifting the fixed address modulo $Q$, CRT gives exactly $12^{\omega(d)}$ cost residues lifting the fixed cost. Thus summation of (1) retains precisely the same address mass as in the denominator, times the displayed product. At most $d^2$ terms of error are needed. This is why the uneven horizontal mass of legal words causes no loss of exponent.

The errors sum to an exponentially small quantity up to $R=2^{\eta L}$ for sufficiently small absolute $\eta>0$. Apply the [fundamental lemma of the combinatorial sieve](https://websites.umich.edu/~lagarias/675notes/Estimate5-2015.pdf) as in [the carry sieve, section 2](chan-pak-carry-sieve.md). The local densities $12/p<1$ have sieve dimension twelve by Mertens' product estimate, omitting the fixed primes. For a sufficiently large fixed $s$ this gives a surviving proportion $\gg L^{-12}$ up to $R^{1/s}$. All heights are odd. Taking $D=1,k=2,L=n-4$ proves assertion 1.

## 3. Placing a block and preserving the individual heights

Use the [shortened reversal block](chan-pak-carry-sieve.md) with a zero suffix. Set $C_*=20$,
$$
 k=\lceil(1/2-\epsilon)\log_2 X\rceil+C_*,\qquad
 L=\lfloor\epsilon\log_2 X\rfloor-2C_*,\qquad
 V=2^{L+1}D+x,\qquad U=2^k V.
$$
Then $F(U)=(2^k-1)V+F(V)+(V\bmod2)$ and $0\le F(V)\le V$ by the recursion. Choose $D$ so $65+65\cdot 2^{k+L+1}D$ is nearest the midpoint $X\pm X^{1/2+\epsilon}/2$ on the requested side. Both the spacing and the variation of $65+65U$ are $O(\sqrt X)$. The additional term $11(F(V)-V+(V\bmod2))$ in $P$ is bounded by $11(V+1)$, less than $X^{1/2+\epsilon}/10$ for large $X$. The whole block fits.

For the $L$-bit reversal $R_L$ the leading separator gives
$$F(V)=F(D)+D(2^{L+1}-1-2R_L(x))+F(x)+(D\bmod2).$$
This follows by appending the bits of `0x`. Two different $x$ change the reversal term by at least $2D$ in absolute value. In $P$ all other changes together are at most $65\cdot2^{k+L}+22\cdot2^L+11$, smaller than $22D$ since $2^{k+L}\le2^{1-C_*}\sqrt X$ and $D\sim X/(130\cdot2^{k+L})$. Thus $P$ itself is injective on the block. Apply section 2 with $\asymp\phi^L$ choices to get assertion 2. In fact each of the other eleven heights is separately injective there by the same inequality with its own coefficients.

## 4. A finite example with exact primes

**FINITE-EXACT.** The word `10100000010001000000010100100000` gives $U=2688812320$, $F=2640229696$. Trial division gives the following ordinary **prime** counts.

| measurement | count | also attained |
|---|---:|---:|
| tree state 100 | 2533331985347 | |
| $A$ | 142069809397 | 994488665779 |
| $P$ | 174238392001 | 1219668744007 |
| $B$ | 442536632579 | $B+2$ by one flip |
| $B+2$ | 442536632581 | |

The two numerical companions are $7A,7P$. This example illustrates simultaneous primality of five entries, independent of the asymptotic sieve. For $U=313043104$ seven of the twelve entries are prime. Run `python3 -B 04-computation/experiments/chan_pak_twelve_counts.py` for [the exact checks](../04-computation/experiments/chan_pak_twelve_counts.py).
