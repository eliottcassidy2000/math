# From the height inequalities to finite factorial indices

For triangular factorials write $P=2n!=m(m+1)$ and $R=\operatorname{rad}(P)$. Here are two distinct ways to reduce the problem to a small finite check. The [sieve](TRIANGULAR.md) is independent of both inputs.

## A recent preprint and a direct cutoff at 5,956

**CITED preprint and independent deduction from its Proposition 4.2.** Kika Zen-U Hotta's [Theorem 1.4, with the proof on page 9](https://hexagonmath.org/pdf/2612.02559v1#page=9) reports the classification $1,6,120$ using a cyclic height inequality. The proof there has cutoff 8,000. The following shorter tail argument and tighter cutoff only require the consecutive case of [Proposition 4.2 and the weight row on pages 6 and 7](https://hexagonmath.org/pdf/2612.02559v1#page=7). The paper is a Hexagon preprint. The cyclic height specialization is an external input here, with no claim of an independent verification of its proof or of a Lean build for triangular factorials.

Use weights $a_1,\ldots,a_{10}$ given by
$$
 736,\ 472,\ 400,\ 328,\ 270,\ 230,\ 199,\ 173,\ 154,\ 138
$$
and $a_r=138$ for $r>10$. With natural logarithms, the necessary inequality for a product of two consecutive positive integers is
$$
              69\log P < 20000+\sum_{p\mid P}a_{v_p(P)}\log p .
$$
Indeed the two factors are coprime, their difference is one and their maximum is at most $\sqrt{2P}$, meeting the size hypothesis.

For $n\ge2^{17}$ the right side is bounded above by $20000+736(1.001)n$, by the [explicit primorial estimate, Lemma 2.1(iv)](https://arxiv.org/pdf/1112.2461#page=3). The left side exceeds $69n(17\cdot0.693-1)$, already larger. For $1\le n<2^{17}$ update the exponent of each prime by factoring $n$ when moving from $2(n-1)!$ to $2n!$. The [directed logarithm check](check_height.py) finds **5,956** as the last index passing the displayed test. Both sides were enclosed separately, so rounding cannot discard a possible solution. The remaining discriminants $8n!+1$ are covered by the [integer sieve](check_triangular.out). This proves the conclusion taking the preprint's product inequality as given.

## Baker's explicit conjecture gives 47 directly

**CONDITIONAL.** The [separate proof](TRIANGULAR.md) using the $7/4$ consequence of Baker's explicit $abc$ conjecture leaves $n\le48$. Using [the conjecture itself, formula 1.2](https://arxiv.org/pdf/1112.2461#page=1), a necessary test for $2\le n\le48$ is
$$
        (5\,\omega!)^2\,2n! < 36 R^2(\log R)^{2\omega},
        \qquad \omega=\pi(n).
$$
This is because $m+1>\sqrt{2n!}$. The last remaining index in this upper screen is **47**. The complete answer under that conjecture is $1,6,120$.

For both comparisons the checker bounds $\log2$ using the positive series for $2\operatorname{atanh}(1/3)$. It encloses $\log_2 p$ by squaring normalized mantissas 32 times, rounding each step down for a lower bound and up for an upper bound. Each step extracts a binary digit and the residual logarithm lies in $[0,1]$. All final comparisons use integers. Run `python3 -B check_height.py | diff -u check_height.out -`.
