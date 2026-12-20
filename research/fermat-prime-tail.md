# A tail of prime labels for every nonzero sign functional

**PROVED with cited inputs.** Write $n\ge33$, $P=2^{2^n}+1$,
$c=0.1317$, $X=P^c$. Suppose $D>1$ is squarefree, has at most
seven prime factors, each larger than $X$, and $D\le P^{1-c}$.
Let $\chi=(\cdot/D)$ be the quadratic character, with
$\chi(2)=\chi(3)=1$. Then
$$
       \boxed{\sum_{e^{500}<q\le X,\ q\ \mathrm{prime},\ \chi(q)=-1}
                                \frac1q > 10^{-5}.}             \tag{1}
$$

At a squarefree composite $P$ with no prime factor at most $X$,
this applies to every nonzero functional on the
[projected sign space](fermat-height-pairing.md#a-deterministic-small-label-alternative).
Indeed let $\lambda$ be the sign vector at 3. The dot product on
$\lambda^\perp$ is nondegenerate as $\lambda\cdot\lambda=1$.
A nonzero $w$ there selects the modulus $D=\prod_{p:w_p=1}p$,
omitting at least one prime since $\mathbf1\cdot\lambda=1$.
This gives all the required conditions.

Consequently the prime labels in this tail still span the projected
space even after deleting an arbitrary collection of reciprocal mass
at most $10^{-5}$. The sum of $1/(st)$ over ordered tail prime pairs
giving nonzero anchored minors exceeds $10^{-10}$. Indeed pick
any nonzero functional to obtain first labels $s$ with nonzero
projection. For each such $s$, pairing against its projection gives
another nonzero functional to which (1) applies. These are conditional
supplies of labels, with no assertion that an unknown rung is composite.

## Changing arbitrary small signs

The constants below use natural logarithms. Put
$$
 L=\log P>5.95\cdot10^9,\quad r=7500,\quad \mu=0.0000292,
 \quad N=\lfloor D^{(1+1/r)/4} P^\mu\rfloor .
$$
Change all negative prime signs at primes up to $Z=e^{500}$ to
positive, extending completely multiplicatively to a function $f$.
If (1) fails, the integers up to $N$ with $f\ne1$ must have a prime
factor above $X$ or one of the unchanged negative primes between
$Z$ and $X$. By the [elementary reciprocal prime sum estimate](fermat-first-round-turns.md#explicit-bound-from-the-first-unknown-width),
$$
 \frac1N\sum_{j\le N}f(j)
 \ge 1-2\cdot10^{-5}
       -2\log\left(\frac{(1-c)(1+1/r)/4+\mu}{c}\right)
       -\frac{40}{cL}
 > 11\cdot10^{-6}.                                            \tag{2}
$$
When $N<X$ the large-prime sum is empty and the same bound holds.

Write $f=\chi*g$ with ordinary Dirichlet convolution. The
multiplicative function $g$ is 2 on each positive power of a
changed prime and zero on all other prime powers, as is seen by
taking the ratio of the two local series. The total cost is
$$
 \sum_{d\ge1}\frac{g(d)}{d^{1-1/r}}
 \le \prod_{5\le p\le Z}\left(1-p^{-1+1/r}\right)^{-2}
 <110000,                                                       \tag{3}
$$
where the product uses primes. For the last inequality use
[Rosser and Schoenfeld (1962), (3.24) and (3.29)](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=7).
At exponent one the product before squaring is less than
$$
          e^\gamma 500(1+1/(2\cdot500^2))/3 <300
$$
by omitting 2 and 3. Lowering the exponent increases its logarithm
by at most
$$
 \frac{1.3\, e^{500/r}}r\sum_{p\le Z}\frac{\log p}p
 < \frac{1.3\cdot 1.07\cdot500}{r}<0.093 .
$$
Here $(1-p^{-1+1/r})^{-1}<1.3$ for $p\ge5$.
Squaring gives (3).

## A short-sum bound with room for the change of signs

For every integer $1\le d\le N$ and $T=N/d$ we claim
$$
                 \frac1T\left|\sum_{j\le T}\chi(j)\right|
                      <9\cdot10^{-11} d^{1/r}.                 \tag{4}
$$
We use the [earlier averaging argument](fermat-first-round-turns.md#explicit-bound-from-the-first-unknown-width)
with a longer shift range
$$
 C=2^{64},\qquad B=\lceil 2rD^{1/(2r)}\rceil,\qquad
 A=\lfloor T/(CB)\rfloor .
$$
In particular $B\le4rD^{1/(2r)}<X$ and $N^2<D$ by $X<D$.
For $F(x)=\sum_{b=1}^B\chi(x+b)$ the complete moment satisfies
$$
 B^{-2r}\sum_{x\bmod D}|F(x)|^{2r}
 \le (2r)^r D/B^r+(2r)^7\sqrt D
 \le 2(2r)^7\sqrt D .
$$
At most $(2r)^r B^r$ tuples have all multiplicities even.
For every other tuple the polynomial of shifts has a root of odd
multiplicity at each prime dividing $D$, since all shifts are
smaller than those primes. The
[Weil bound, Theorem A.1](https://link.springer.com/article/10.1007/s40879-021-00521-5)
then gives at most $2r\sqrt p$ locally. The factor $2r$ in $B$
removes the exponentially large pairing factor in the first term.

For $T\ge CB$, there are $M\ge A/2\ge T/(4CB)$ positive
$a\le A$ coprime to $D$, since at most $7A/X$ are lost.
Average shifts $ab$ over these $a$ and $1\le b\le B$.
The counts $I(x)$ of representations $j/a=x\bmod D$ for
$1\le j\le T$ have total at most $MT$ and second moment at most
$2TA(1+\log A)$. Indeed a collision implies an integer equality
by $TA<D$, so the same coprime-pair count used in the earlier
argument applies. Hölder gives
$$
 \begin{aligned}
 \frac1T\left|\sum_{j\le T}\chi(j)\right|
 &\le\frac2C+
    \left(\frac{32CB(1+L)(2r)^7\sqrt D}{T^2}\right)^{1/(2r)}\\
 &\le\frac2C+
    \left[512r C(1+L)(2r)^7\right]^{1/(2r)}
                e^{-\mu L/r}d^{1/r}.
 \end{aligned}
$$
The first inequality is trivial for $T<CB$ because $CB<\sqrt D$.
The last line uses $N\ge D^{(1+1/r)/4}P^\mu/2$. After dividing
by $d^{1/r}$ its upper bound is largest at $d=1$ and decreases
for $L\ge5.95\cdot10^9$, proving (4).

By convolution, (3) and (4) give
$|\sum_{j\le N}f(j)|/N<9.9\cdot10^{-6}$, contradicting (2).
The argument in fact allows changing **any** set of negative prime
signs below $X$ with the left side of (3) at most $110000$. The
remaining negative primes up to $X$ must have reciprocal sum
above $10^{-5}$.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_prime_tail.py`.
The [checker](../04-computation/experiments/fermat_prime_tail.py)
checks the numerical margins with rational inequalities. It needs
neither prime tables nor a factorization of an unknown rung.
