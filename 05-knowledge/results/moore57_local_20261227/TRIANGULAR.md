# Triangular factorials from the consecutive pair and its Pell index

**CONDITIONAL.** Under Baker's explicit $abc$ conjecture the largest triangular factorial is **120**. The conjecture reduces the factorial index to $n\le48$. Even the exponent-two bound on the consecutive pair alone gives $n\le113$. These bounds use different assumptions from a tower-sized effective $abc$ cutoff.

**FINITE-EXACT.** Through $n=2^{25}=33,554,432$ the complete list of $(n,m,n!)$ with $n!=m(m+1)/2$ is
$$
 (0,1,1),\quad(1,1,1),\quad(3,3,6),\quad(5,15,120).
$$
**PROVED.** The fundamental Pell solution of any further example would already have almost all the repeated ramified primes of the factorial. The last section specifies exactly what this means. See [the cyclic height argument](HEIGHT.md) for a recent preprint reporting the full classification and an independent finite cutoff from its product inequality. That argument is separate from the conditional statements here.

## The additive triple with known radical

Write $P_n=\prod_{p\le n}p$, over primes. A solution with $n\ge2$ gives
$$
                  m+1=c,\qquad m(m+1)=2n!,\qquad
                  \operatorname{rad}(1\cdot m\cdot c)=P_n .
$$
The discriminant triple $(1,8n!,8n!+1)$ introduces uncontrolled prime factors of $2m+1$. The consecutive triple $(1,m,c)$ keeps the radical independent of $m$. In particular $c>\sqrt{2n!}$. This sharpens the [radical versus height comparison](../../../01-canon/theorems/THM-3833-abc-conditional-cube-radical-and-hyperbolic-power-finiteness.md) of THM-3833 in this special setting and retains the [additive condition](../abc_euler_product_phases_and_radical_defect_20261127/README.md) that prime labels alone lose. The finiteness argument using $abc$ for triangular factorials has also been [discussed publicly](https://mathoverflow.net/questions/272225/another-weak-form-of-the-abc-conjecture).

**CITED conditional implication.** [Laishram and Shorey, Conjecture 1.2 and Theorem 1](https://arxiv.org/pdf/1112.2461#page=2) give $c<R^{7/4}$ for a coprime sum of positive integers with radical $R$, assuming Baker's explicit conjecture. Applying it here gives $(2n!)^2<P_n^7$. Merely assuming $m+1\le\operatorname{rad}(m(m+1))^2$ for all positive $m$ gives $2n!<P_n^4$. Neither power bound is being deduced from ordinary finiteness in $abc$.

Both tests fail for every $n\ge768$. Indeed $P_n<4^n$ by induction. For $2r+1\ge3$ the primes above $r+1$ divide $\binom{2r+1}r<4^r$ since the two middle entries are equal. The even steps above 2 add no prime. Now $n!>(n/e)^n>(n/3)^n\ge256^n>P_n^4$, using the integral of $\log x$. The [integer check](check_triangular.py) finds the last passing indices 48 and 113 respectively. Testing $8n!+1$ for squareness in the residual range finishes both conditional proofs.

## How weak an additional estimate would suffice?

**FINITE-EXACT.** For $N=2^{25}$ the [sieve](triangular.cpp) scans every $0\le n\le N$. It passes the survivors through 26 primes just above $N$, retaining only indices with $8n!+1$ a square modulo each prime, zero allowed. Each step computes $8n!$ from its predecessor with 64-bit multiplication. Both factors are smaller than $2N$, so the products fit. The first five primes use the explicit set of squares, the rest Euler's criterion. Every integer solution survives every filter. Direct substitution suffices for the four remaining indices. The [output](check_triangular.out) lists every modulus and survivor count. No record for the largest search is claimed.

For any further solution, with natural logarithms,
$$
               \log c>\tfrac n2(\log n-1),\qquad n>N .
$$
Consequently **either one** of the following hypothetical estimates suffices on its own for the 120 conclusion. They are sufficient conditions formulated here, with no assertion that the general estimates have been proved.

1. For consecutive positive integers $v,v+1$ with radical $R=\operatorname{rad}(v(v+1))$ equal to a primorial $P_y$ for some integer $y>N$, suppose $v+1\le10^{2,000,000}R^8$. By [Laishram and Shorey, Lemma 2.1(iv)](https://arxiv.org/pdf/1112.2461#page=3), $\log P_n<1.000081 n$. But
$$
 \frac{25\log 2-1}{2}>8(1.000081)+\frac{2,000,000\log 10}{N}.
$$
2. For every integer $y>N$, suppose all consecutive $y$-smooth pairs $v,v+1$ have $v+1\le y^{47y/100}$. A $y$-smooth integer has no prime factor above $y$. Apply the estimate at $y=n$, where $0.03\log n>1/2$. This version requires no explicit estimate for primes.

The first estimate tolerates a large constant. The second allows a growing exponent relative to an exponential in $y$. Both hypotheses concern whole families of consecutive integers. In fact a further example would have $abc$ quality $\log c/\log P_n>8.16$.

## A smaller tower from a different external threshold

**CITED input, PROVED implication.** The [EffectiveABC statement and verification report](https://math.mit.edu/~drew/abc/index.html#EffectiveABC) print the precise `log_radical_bound` interface at lines defining `wittLength`, `digitCount` and `heightThreshold`. We use only that displayed implication as an external input. No Lean build is claimed here. The [older repository ledger](../../reference/CORE-PAPERS-ABC-IUT.md) concerns different assumptions. This calculation uses no IUT inference.

Take $\eta=64000/128001<1/2$, $d=2^{2^{6400050}}$, $H=2^{d^3}$. These are the stated digit count and threshold since $50\lceil64000/\eta\rceil=6400050$. The input says that for $\log c\ge H$ one has $(1-\eta)\log c<\log P_n$. That fails on any further solution, so $\log c<H$. In particular
$$
         n<\frac{4H}{\log H}<H<\operatorname{tow}_3(6400052),
         \qquad \operatorname{tow}_{j+1}(x)=2^{\operatorname{tow}_j(x)},
         \quad\operatorname{tow}_0(x)=x .
$$
Indeed $n\ge4H/\log H$ implies $\log n-1>\tfrac12\log H$, forcing $\log c>H$. The last comparison uses $3\cdot2^{6400050}<2^{6400052}$. This cuts two tower levels from the proposed comparison $2\operatorname{tow}_5(2\cdot10^{15})$ with this convention. It still leaves an interval far beyond practical computation. The small cutoffs above use additional hypotheses.


## The ramified part of the fundamental Pell solution

**PROVED necessary condition without an $abc$ assumption.** Suppose a further solution exists. Write
$$
 X=2m+1,\quad 8n!=DY^2,\quad D\text{ squarefree},\quad
 L=\prod_{n/2<p\le n}p .
$$
Each prime in $L$ has valuation one in $8n!$, so $L\mid D$. Also $D>1$ since $X^2-DY^2=1$ has $Y>0$. Take the smallest number $\alpha=X_1+Y_1\sqrt D>1$ with positive integer coefficients and norm one. Then
$$
 X+Y\sqrt D=\alpha^k,\qquad k<2\log_2 n,\qquad
 \boxed{\ \frac{D/L}{\gcd(D,Y_1)}\in\{1,3\}\ } .
$$
In particular every prime $p>\sqrt n$ with $\lfloor n/p\rfloor$ odd and at least three already divides both $D$ and $Y_1$. A later power of the Pell unit cannot supply those divisibilities.

To see the representation, divide $X+Y\sqrt D$ by the largest power of $\alpha$ not exceeding it. The quotient has integer coefficients since $\alpha^{-1}=X_1-Y_1\sqrt D$. Any norm-one quotient strictly between 1 and $\alpha$ has positive coefficients, contradicting minimality. Write $\alpha^j=X_j+Y_j\sqrt D$. Multiplication gives $X\ge X_1^k$, and $Y_1\mid Y$.

First bound the index with the 2-adic valuation. For odd $j$, $Y_j/Y_1$ and $X_j/X_1$ are both odd. For instance, in the binomial expansion reduce $DY_1^2=X_1^2-1$ modulo 2. If $X_1$ is odd only the term with the smallest power of $DY_1^2$ survives, and if it is even only the term with the largest power survives. Doubling gives $Y_{2j}=2X_jY_j$ and $X_{2j}=2X_j^2-1$. Thus
$$
 v_2(Y_k/Y_1)\le v_2(k)+v_2(X_1),
 \qquad v_2(8n!)\le2\log_2 X_1+2\log_2 k .
$$
The second inequality follows from $8n!=(X_1^2-1)(Y_k/Y_1)^2$, separating the cases $X_1$ odd and even. Now $v_2(n!)=n-s_2(n)$, with $s_2$ the binary digit sum, and $X<3n^{n/2}$. Thus $k\le\log_2 X<n^2$ and
$$
 \log_2 X_1 > n/2-3\log_2 n > n/3 .
$$
Here $n>2^{25}$. Comparing $k\log_2 X_1$ with $\log_2 X$ gives $k<2\log_2 n$.

For $p\mid D$, $p\ge5$, one has
$$
                        v_p(Y_k)=v_p(Y_1)+v_p(k).
$$
Indeed the term linear in $Y_1$ in the expansion of $Y_h$ is $hX_1^{h-1}Y_1$ with $p\nmid X_1$. For $p\nmid h$ it has strictly least valuation. For $h=p$ every intermediate odd term contains both $p$ from the binomial coefficient and $p$ from $D$, and the last contains $D^{(p-1)/2}$. Again the linear term has strictly least valuation. Iterating proves the formula. It also holds for $p=2\mid D$ by the doubling rule with $X_1$ odd.

Take now $p\mid D/L$, $p\ne3$. The valuation in $8n!$ is odd and at least three, so $p\mid Y$. For $p>2\log_2 n$ the index is too small to contribute. For $p\le 2\log_2 n$ we have
$$
 v_p(Y)\ge(\lfloor n/p\rfloor-1)/2
     \ge n/(4\log_2 n)-1 >\log_2 k .
$$
For the last step $n>8(\log_2 n)^2$ throughout this range. Either way $p\mid Y_1$. Conversely no prime of $L$ divides $Y$, hence none divides $Y_1$. Only 3 is left undetermined, since the cubic term $DY_1^3$ can tie the linear term at 3. This proves the claimed quotient.

**Reproduction.** Run `python3 -B check_triangular.py | diff -u check_triangular.out -` here with assertions enabled and a C++17 compiler. The [script](check_triangular.py) uses rational bounds for the logarithms, integer comparisons in the small radical tests, and a temporary executable for the modular sieve.

