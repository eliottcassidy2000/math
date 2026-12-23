# Exact paired centers in the five-digit windows

**PROVED.** For every sufficiently large dyadic $X$ at least
$X^{0.578}$ different $N\in[X,2X)$ have no prime divisor through
$X^\eta$ for a fixed $\eta>0$ and have at least $X^{0.046}$ distinct
canonical right addresses giving **exact zero** in the
[five-digit window](chan-pak-quinary-tensor.md#1-keep-both-products-when-the-target-is-prescribed).
Use the same definitions with $N$ in place of $p$ and require full
primitivity of the actual right port as well. Each hit realizes
$N,7N$ simultaneously by the same cores. The moving fours and the
two resolutions of each quintic pair remain available. Each final
input is primitive and has content one. The targets need not be prime.

Here and below use the notation $U,Y,Z,A,B,\mu,\nu,S,S_0$ of that
note. Thus $U=X^{1/4}$, $Y=X/(BU)$, $A/B\asymp X^{\mu-\nu}$.
The [unscaled narrow result](chan-pak-seven-cut-exact.md) gives
larger exponents in separate lanes. This proof keeps the same base
in **both** lanes and logarithmically many nontrivial mobile factors.
It uses the [two-string edit](chan-pak-fixed-coordinate-edits.md)
to pay for imprimitive left inputs, and accounts for the unequal
lengths of the two ends of a collision.

## 1. Simultaneously sieved and primitive right inputs

Use a full canonical binary cylinder with
$$
       1.40Y\le v\le1.45Y,\qquad 0.742\le g(v)/v\le0.747 .
$$
In this note $n=\log_2Y+O(1)$ denotes word length. There is such a
cylinder with a contiguous free middle of $n-O(1)$ bits.
Choose the leading bits within a
single length, then choose the low bits to put the complemented
fraction strictly inside the indicated slope interval, as in
[the original narrow construction](chan-pak-seven-cut-exact.md#1-a-positive-fraction-of-fully-primitive-binary-addresses).

We will use left ports with $h=u=1$ modulo every prime of $S$.
This choice requires a compatible right cylinder sieve. At $S$
take $v=0$ at $13,19,23$, $v=1$ elsewhere, and take $g$ a unit
avoiding $Ag+Bv=0$ at every such place. This is possible since
the primes dividing $A$ have $v=1$ and $A,B$ are coprime.
Take $K=P(2)$ a unit at $S_0$. In addition require $g$ a unit at
all odd primes through $Z=(\log X)^2$ outside $S$.

Let $\mathcal E$ denote these conditions. The [relative estimate
(3)](chan-pak-quinary-tensor.md#2-a-growing-square-of-actual-and-requested-residues)
with $M=1$ and the same inclusion-exclusion gives
$\Pr(\mathcal E)=a_X\asymp1/\log Z$.
Here the progression is just the fixed address conditions and the
first character can include all the fixed $g$ residues, multiplying
the summary cost by a constant. For primes
$$
       Y^{0.23}<\ell\le Y^{1/2-\omega},
       \qquad \omega=(\log Y)^{-1/2},
$$
adjoin $\ell\mid v$ to the progression. The two endpoint runs now
leave at least $2\omega\log_2Y-O(1)$ free sites. This is still
$\gg\sqrt{\log X}$, whereas every truncated divisor has logarithm
$O((\log\log X)^3)$. The same proof therefore gives
$$
               \Pr(\mathcal E,\ell\mid v)
                         =(1+o(1))a_X/\ell                       \tag{1}
$$
uniformly. This moving cutoff matters since $a_X\to0$.

Delete common prime factors of $g,v$ as follows.

* Primes through $Z$ have already been eliminated. Up to $Y^{0.23}$
  use the [four-block estimate (1)](chan-pak-seven-cut-terminal.md#a-moving-prime-estimate-using-four-blocks)
  at residue zero. This costs $O(Z^{-0.05})=o(a_X)$ of all words.
* Up to $Y^{1/2-\omega}$ count all divisors of $v$ in this range
  above $Y^{0.23}$. By (1) and Mertens' prime sum estimate the
  fraction lost is at most $(\log(0.5/0.23)+o(1))a_X<0.79a_X$
  eventually.
* Between $Y^{1/2-\omega}$ and $Y^{1/2+\omega}$ drop the conditions.
  Counting multiples of each prime in the cylinder costs at most
  $\sum_\ell1/\ell+O(Y^{-1/2+\omega})=O(\omega)=o(a_X)$.
  The remainder in $\sum_{\ell\le y}1/\ell=\log\log y+C+O(1/\log y)$
  over primes follows by partial summation of
  [Mertens' weighted estimate (1)](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/).
  The bounded error there contributes a constant plus a tail
  $O(\int_y^\infty dt/(t\log^2t))$ and an endpoint $O(1/\log y)$.
* Above $Y^{1/2+\omega}$ a common prime forces the reduced denominator
  of $g/v$ to be $O(Y^{1/2-\omega})$. There are $O(Y^{1-2\omega})$
  such fractions. Each is within $O((\log Y)/Y)$ of the reversed
  binary fraction on a grid of spacing $\asymp1/Y$, with distinct
  grid values. This costs $O(Y^{-2\omega}\log Y)=o(a_X)$.

We have $\gg Y/\log Z$ suitable **primitive** right addresses.

## 2. One left library for all right addresses

Use the [fixed-coordinate sieve](chan-pak-fixed-coordinate-edits.md#a-single-varying-port-with-a-power-sized-modulus)
with fixed primes $S$, left scale $0.80U\le u\le0.81U$ and
$0.8\le h/u\le0.9$. Require $h=u=1$ at $S$ and the stated left
second-slot tests. Denote the size of the raw library at any fixed
pair of edit strings by $L\ge U^{1.258+\xi}$ for some $\xi>0$.
The free suffix and edit lengths, the choice of middle words and all
fixed tests are common to every right address.

For each surviving right address sieve the product
$$
                       h N,\qquad N=Ag h+Bv u
$$
through $X^\eta$. The coefficients now have moving factors, so we
give the change to that proof. At the fixed places the tests were
chosen to ensure $N\ne0$. Outside $S$ the row $(Ag,Bv)$ does not
vanish modulo any prime, since $\gcd(g,v)=1$. Its zero line and the
line $h=0$ coincide when $\ell\mid v$ and are distinct otherwise.
The local excluded density is therefore $1/\ell$ or
$2/\ell-1/\ell^2$. The uniform residue estimates for the left
pair do not depend on either coefficient. For each squarefree
sieve divisor $d$ their error after summing cells is
$O(d^2 X^{-\kappa})$, exactly as for fixed coefficients.
The [fundamental lemma](https://websites.umich.edu/~lagarias/675notes/Estimate5-2015.pdf)
applies with dimension at most two, giving a fraction
$\gg1/(\log X)^2$ at each right vertex before deletion.
The equal-weight two-string deletion of large common primes of
$h,u$ costs a negative power on average over the edit strings,
since $u$ is unchanged. All smaller common primes were sieved out.

Sum over the right addresses **before fixing the edits**, then choose
one pair of edit strings attaining the average. Thus the same $L$
distinct left ports before filtering suffice for
$$
                         \gg LY/((\log X)^2\log Z)                \tag{2}
$$
eligible edges. All orders are $O(\log X)$. The boxes give
$1.12X\le N<1.2X$ for sufficiently large $X$. Also
$$
 1\le \frac{v(Bu+3Ah/4)}N
 =1+\frac{3/4-g/v}{Bu/(Ah)+g/v}
 \le 1+\frac{Ah}{100Bu}.
$$
Thus this is exactly the stipulated window at the **resulting**
integer, and $g_0=g$. The remaining guards and primitivity tests
hold by construction. At fixed $N$ the same $v$ cannot appear twice,
since $Ag$ is invertible modulo $Bv$ and $0<h<Bv$.

## 3. The shorter side of a reversal collision

Let $W(N)$ count surviving edges. Remove words with a constant run
longer than $\lceil12\log_2 n\rceil$ at cost $O(LY n^{-11})$.
Write $P=B/A$. We claim that
$$
   \sum_N W(N)^2\le L^2 2^{t_0}Y^{1+o(1)},\qquad
   t_0=\left\lceil n/4-0.129\log_2 U+\tfrac14\log_2 P\right\rceil.
                                                                    \tag{3}
$$
Use the [primitive collision calculation](chan-pak-zero-fiber.md#the-divisor-forced-by-a-collision)
with row $(Ah,Bu)$ in place of $(h,2u)$. To spell out the change,
fix one left port and compare two addresses $v-1,v'-1$ with common
high prefix of length $t\ge t_0$ and common low suffix of length $s$,
both maximal. Let $w=n-s-t$, and let $d,e'$ be the difference of
the two $w$-bit middles and the difference of their reversals.
Both are odd. Primitivity implies $Ah\mid d$. With prefix value $J$
and suffix value $Z_0$, the same pair expansion gives
$$
   ((1+Bu/(Ah))2^s-R_s Z_0)d-J e'=O(2^w),
$$
where $R_s$ reverses $s$ bits. The right side depends only on the
middles and two boundary bits. The run bound gives
$|d|,|e'|\ge2^w/n^{O(1)}$, while $J\asymp 2^t$ and the first
coefficient is comparable to $P2^s$. Therefore
$t-s=\log_2 P+O(\log n)$. In particular
$$
      2^w\le n^{O(1)}Y^{1/2}U^{0.258}P^{1/2}.
$$

For fixed middles and boundary bits, two solutions in $(R_s Z_0,J)$
differ along the primitive direction $(e',-d)/\gcd(d,e')$.
Use the **shorter** $s$-bit interval and
$M_{ij}=\max(|d|,|e'|)/\gcd(d,e')$. The number of solutions per
left port is
$$
 n^{O(1)}\left(1+\frac{2^{(n-w)/2}P^{-1/2}}{M_{ij}}\right).
$$
For the constant term count pairs satisfying $Ah\mid d$ at fixed
port, giving $O(L4^w/(AU))$. For the progression term fix the
middles first. At most $U Y^{o(1)}$ ports have $h\mid d$ by the
divisor bound. Using the reversal sum
$\sum 1/M_{ij}\ll w 2^{3w/2}$ of
[THM-5141, B2](../01-canon/theorems/THM-5141-one-apex-counts-three-quarters-exponent-reversal-graph-energy.md)
gives $U Y^{1/2+o(1)} P^{-1/2}2^w$.
Both are at most $LY^{1+o(1)}$, since $L\ge U^{1.258}$ and
$P/A=B/A^2=O(1)$ by $\nu<2\mu$. The factor $P^{1/2}$ cancels
in the second estimate. Sum over the lengths and include diagonal
pairs. Cauchy–Schwarz over the $L$ left ports and $2^{t_0}$ prefix
classes proves (3).

The first moment (2) is $\gg X^{1+0.258/4-\nu+\xi/4}/
((\log X)^2\log Z)$. Since $0.258/4-\nu=0.046211\ldots$,
discarding targets with fewer than $X^{0.046}$ edges costs a
negligible fraction. Cauchy–Schwarz now gives at least
$$
        Y^{3/4-o(1)}U^{0.129}P^{-1/4}
   =X^{(3/4)(3/4-\nu)+0.129/4-(\nu-\mu)/4-o(1)}
   =X^{0.578919\ldots-o(1)}
$$
different targets, proving the stated bound. This is a projection
of actual zero-error witnesses. It does not prove that even one
of the resulting targets is prime.
