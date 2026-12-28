# Triangular factorials and all 5,040 divisor multipliers

**CONDITIONAL.** If every positive integer \(u\) satisfies
\[
 u+1\le \operatorname{rad}(u(u+1))^2, \tag{R}
\]
then the largest triangular factorial is \(5!=T_{15}=120\).
The proof gives \(n\le113\) before any square tests. The stronger explicit
abc conjecture of Baker gives \(n\le48\). A separate route below uses a recent
preprint's weighted inequality in place of (R).

**FINITE-EXACT.** Without either assumption, integer and modular arithmetic give
exactly \(n=1,3,5\) through \(10^6\) for \(n!=T_u\) with \(n\ge1\). Including
\(0!\) duplicates the value 1. Any further solution forces **each** of \(u,u+1\)
to have at least 175 distinct prime factors. The concurrent
[extended sieve](../05-knowledge/results/moore57_local_20261227/TRIANGULAR.md)
raises this to **804** per endpoint below. It independently obtained
the same cutoffs 113 and 48. Its [height refinement](../05-knowledge/results/moore57_local_20261227/HEIGHT.md)
for the single multiplier 2 gives 47 using Baker directly and 5,956
using the weighted assumption. Here we also treat all 5,040 divisors
simultaneously.

## Why the tower appeared

Set \(T_u=u(u+1)/2\), \(P_n=\prod_{p\le n}p\). The key invariant for \(n\ge2\) is
\[
 u(u+1)=2n! \quad\Longrightarrow\quad \operatorname{rad}(u(u+1))=P_n .
\]
At \(\epsilon=1\), [Theorem A of the OpenAI abc preprint](https://github.com/openai/math/blob/main/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L125-L135)
uses a maximum of the radical square and \(\operatorname{tow}_6(2\cdot10^{15})\),
where each tower step exponentiates base 2. Since \(u+1>\sqrt{2n!}\ge2^{n/2}\),
the tower alternative gives precisely \(n<2\operatorname{tow}_5(2\cdot10^{15})\).
The radical alternative gives the much smaller bound below. Dropping the
tower alternative requires another input. The usual qualitative abc statement
with an unspecified constant gives finiteness alone.

## A sharper conditional test that works for many multipliers

Suppose \(u(u+1)=d\,n!\), where \(d\ge1\) has all prime factors at most \(n\).
Under (R),
\[
 n!\le d\,n!<(u+1)^2\le P_n^4.
\]
For \(n\ge768\), integration of \(\log x\) gives \(n!>(n/e)^n>256^n\).
Also \(P_n\le4^n\) by induction. For \(n=2m\) the new primes above \(m\)
divide \(\binom{2m}{m}\le4^m\). For \(n=2m+1\) the new primes above \(m+1\)
divide \(\binom{2m+1}{m}<4^m\) for \(m\ge1\), since the two largest terms are equal.
This excludes \(n\ge768\). Exact integer comparisons through 767 give
\[
 \max\{n:n!<P_n^4\}=113,\qquad
 \max\{n:(n!)^2<P_n^7\}=48 .
\]
The second test uses the exponent \(7/4\) in place of 2 in (R), a consequence
of Baker's explicit conjecture by [Laishram and Shorey, Theorem 1](https://arxiv.org/pdf/1112.2461#page=2).
They also discuss the conjectural exponent 2 without a prefactor. The
argument here uses only consecutive pairs.

For \(d=2\), the test \(8n!+1=(2u+1)^2\) gives exactly
\((n,u)=(1,1),(3,3),(5,15)\). For a control, \(n!+1=b^2\) at \(n\ge4\)
gives the consecutive pair \((b-1)/2,(b+1)/2\) of product \(n!/4\) with
the same radical \(P_n\). The two comparisons with this product give cutoffs
114 and 49, respectively. The tail still follows since \(n!>4\cdot256^n\)
for \(n\ge768\), using \(e<2.72\). The square tests give \(n=4,5,7\).

## One divisor lattice containing 5,040, 55,440, 19 and 28

The proposed integer has a useful structure independent of its record status.
\[
 M=293318625600=2^6 3^4 5^2 7^2\cdot11\cdot13\cdot17\cdot19,
 \qquad \tau(M)=7\cdot5\cdot3^2\cdot2^4=5040=7!.
\]
Take **every** \(d\mid M\). For \(n\ge19\), adjoining any such multiplier leaves
\(P_n\) unchanged. This transfers the cutoff to 5,040 equations at once.
The following table for \(u(u+1)=d\,n!\) is FINITE-EXACT through \(n=6428\)
and complete under either (R) or the weighted hypothesis below.

| \(n\) | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 through 6428 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Number of \((d,u)\) | 93 | 95 | 79 | 33 | 25 | 6 | 4 | 2 | 0 |

The total is 337. The last two solutions are \((d,u)=(416,4095)\) and
\((678300,165375)\). Their even endpoints are \(2^{12}\) and \(2^9\cdot17\cdot19\).
The first recovers the power-of-two neighbor in \(T_{2^a-1}=2^{a-1}(2^a-1)\),
which also explains \(6,28,120\) at \(a=2,3,4\). Being triangular in this way
does not imply perfection. In the table \(d=28,n=2\) gives \(u=7\).
In fact 6 is the only positive even perfect factorial. The Euclid–Euler form
requires a prime odd part, while \(3\cdot5\mid n!\) for \(n\ge5\), and the
four smaller factorials are immediate.

## Independent weighted route and literature status

**CITED as a preprint claim.** [Kika Zen-U Hotta, Theorem 1.4](https://hexagonmath.org/pdf/2612.02559v1#page=2)
already states the full triangular factorial classification and uses
\(n<8000\) in [the proof](https://hexagonmath.org/pdf/2612.02559v1#page=9).
The paper invokes an intermediate cyclic height inequality. I have not audited
that input or its transfer to this application. The following implication
isolates exactly the imported inequality and independently handles the tail.

**CONDITIONAL.** Use only the consecutive case of
[Hotta, Proposition 4.2](https://hexagonmath.org/pdf/2612.02559v1#page=7).
For \(X=u(u+1)\), suppose
\[
 69\log X < \sum_{p\mid X} w_{v_p(X)}\log p+20000,\qquad
 (w_1,\ldots,w_{10})=(736,472,400,328,270,230,199,173,154,138)
\]
with \(w_j=138\) for \(j>10\). Consecutive positive endpoints are coprime
and the larger is at most \(3\sqrt{X}\), as required. Logs here are natural.
If \(X=d\,n!\) with every prime of \(d\) at most \(n\), the weights decrease,
so the right side is at most
\[
 \sum_{p\le n}w_{\lfloor n/p\rfloor}\log p+20000.
\]
This monotonicity is the reason one test suffices for all multipliers.

For \(n\ge10^6\), put \(m=\lfloor n/2\rfloor\). The product of the primes
\(m<p\le n\) divides \(n!/(m!)^2\le n2^n\). The primes up to \(m\) have
product \(P_m\le4^m\). Hence the right side is at most
\(1208n\log2+736\log n+20000\). The left side exceeds
\(69\cdot18 n\log2=1242n\log2\), since \(n/e>2^{18}\).
The gap dominates \(736\log n+20000\) as \(\log_2 n\le\sqrt n\le n/1000\).

For \(6429\le n\le10^6\) the replay bounds \(16\log_2 p\) above by
\(b_p=\operatorname{bitlength}(p^{16})\) and \(16\log_2 j\) below by \(b_j-1\).
Writing \(B(x)=\sum_{p\le x}b_p\), the upper sum in these units is exactly
\[
 \sum_{p\le n}w_{\lfloor n/p\rfloor}b_p
 =736B(n)-\sum_{i=2}^{10}(w_{i-1}-w_i)B(\lfloor n/i\rfloor).
\]
This uses the same rounded weight for each prime throughout. The constant
becomes less than \(30000\cdot16\) because \(\log_2 e<1.5\).
The lower bound \(69\sum_{j\le n}(b_j-1)\) beats this full upper bound for
every index in the interval. The last index left by this particular rounding
is 6428. All smaller indices are covered directly by the divisor table.

## Unconditional obstruction and replay

The modular test accumulates \(n!\) modulo each of the first 24 primes
above \(10^6\), testing \(8n!+1\) and \(n!+1\) against the full square sets
including zero. Only the displayed small solutions survive either test,
and integer roots verify them. For the divisor table the test uses up to
32 primes above 6428 on \(1+4dn!\), then exact square roots on every survivor.
An independent integer square test repeats the full divisor table through 113.

Suppose \(u(u+1)=2n!\) is a further solution. Each endpoint \(H\) satisfies
\(n!\le H^2\), and \(v_p(H)\le n/(p-1)\). At 2 the extra factor is paid for by
\(v_2(n!)\le n-1\). Consequently
\[
 n< e\prod_{p\mid H}p^{2/(p-1)}.
\]
As \(\log p/(p-1)\) decreases, 174 primes can contribute no more than the
first 174, ending at 1033. Rounding each factor upward to six decimal places
by integer powers and using \(e<2.72\) gives an upper bound of 994,508.
This contradicts \(n>10^6\). Thus each endpoint needs at least 175 primes,
and their prime sets are disjoint by consecutivity. This is a necessary
condition alone. It leaves open the tail without an external height bound.

## A much weaker sufficient hypothesis

**CONDITIONAL.** The million-index sieve makes the following much looser
bound sufficient on consecutive positive integers, even if one only
assumes it for radicals containing every prime through a million.
\[
 u+1\le 10^{170000}\operatorname{rad}(u(u+1))^6. \tag{W}
\]
Indeed, any further triangular factorial has \(n>10^6\). Use the
[explicit Chebyshev bound quoted by Dusart, p. 4](https://arxiv.org/pdf/1002.0442#page=4),
\(\log P_n<1.000081n\). Integration gives
\[
 \log(u+1)>\tfrac n2(\log n-1)>6.4075n.
\]
In particular a counterexample would have abc quality
\(\log(u+1)/\log P_n>6.4\). Even subtracting \(6\log P_n\) leaves
more than \(.407n>170000\log 10\). This contradicts (W).
This is an explicit extra assumption. A bound with an unspecified
constant in place of the displayed one need not give this cutoff.

## Incorporating the larger concurrent sieve

**FINITE-EXACT.** We reproduced the independent
[C++ sieve](../05-knowledge/results/moore57_local_20261227/triangular.cpp)
through \(2^{25}=33554432\), with only indices 0, 1, 3, 5 remaining.
The product obstruction above now requires **804 distinct primes
in each endpoint**. With \(d=2^{14}\), use
\(\operatorname{bitlength}(p^d)/d\) as an upper bound on \(\log_2 p\).
For \(\log_2 e\) use
\(\operatorname{bitlength}(\lfloor(272/100)^d\rfloor)/d\).
This is valid since the next power of two is an integer strictly
above the floor. Rounding each contribution to the log product
up to units of \(2^{-52}\), the first 803 primes ending at 6163
give a total below 24.9996, including the factor \(e\).
Hence even the maximal possible product for 803 primes is too small.

**CONDITIONAL.** It also suffices to assume the weaker bound
\[
 u+1\le 10^{2300000}\operatorname{rad}(u(u+1))^8
\]
for consecutive pairs whose radical contains every prime through
\(2^{25}\). For \(n>2^{25}\), the same estimates give
\(\log(u+1)>8.164n\) and \(\log P_n<1.000081n\). The abc quality
would exceed 8.16, and the log excess over the eighth power exceeds
\(.163n>2300000\log 10\). This route needs no cyclic height input.

Run from the repository root with standard Python 3 and a C++17 compiler.
The second command reproduces the separate
[large sieve output](../05-knowledge/results/moore57_local_20261227/check_triangular.out).

    python3 04-computation/experiments/torus_triangular_factorials.py
    c++ -O3 -std=c++17 05-knowledge/results/moore57_local_20261227/triangular.cpp -o /tmp/torus-tri-sieve && /tmp/torus-tri-sieve

The expected Python output is in [torus_triangular_factorials.txt](../04-computation/experiments/torus_triangular_factorials.txt).
