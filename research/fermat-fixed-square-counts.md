# Two Pascal masks at 1 and 27 from a single square count

**Subsequent strengthening.** The [growing sieve and boundary count](fermat-mask-at-one.md)
show that the first mask alone suffices at every width here.
At index 33 the exact test within the original window uses
positions 2 through 27. A [sparse alternative](fermat-sparse-fixed-digits.md)
uses 22 positions through bit 33. These criteria leave the uniform
failure of the prime pattern open.

**PROVED with a finite integer bound.** For \(n\ge33\) put
\(k=2^n,\ P=2^k+1\). Start one chip at each integer \(1\le y\le2^{k-1}\),
square once modulo \(P\), and let \(H(x)\) count arrivals at \(x\).
Use the same array for both readings
\[
 N_s=\sum_{\substack{x^2=x\bmod P\\x\ne0}} H(sx),\qquad s=1,27 .
\]
Equivalently, count starts with \(y^2\ne0,\ y^4=sy^2\bmod P\).
This second description needs no list of fixed points.

Take the largest integer \(l\) satisfying \(2^l+l\le 2n+4\).
Set \(m=2^{n-l},\ b=n-l+1,\ W=2^b-1\). Then
\[
 \boxed{
 \begin{split}
 P\text{ prime}
   &\iff (N_1,N_{27})\equiv(1,0)\pmod{2^b}\\
   &\iff \binom{N_1-1+W}{W}\equiv
         \binom{N_{27}+W}{W}\equiv1\pmod2 .
 \end{split}}                                                     \tag{1}
\]
Here \(N_1\ge1\) from \(y=1\). The last step is the binary Pascal
rule. For \(a\ge0\), adding a string of \(b\) ones to \(a\)
has no carry precisely when its low \(b\) bits vanish. At \(n=33\)
we use \(l=6,\ b=28\). The two tests use 28 low bits of each count,
with a single binary answer from each. They are distinct from the
[two selected evaluations of the quadratic product](fermat-four-bits.md).
A zero in either new mask forces a zero among the original four bits,
and conversely.

**OPEN.** The argument excludes a composite imitating the prime
pattern. It does not exclude a prime. It has not computed either
mask at \(F_{33}\). A pass through half the residue space is enormous.
The exponent of the congruence on starts has become small at the
expense of that space.

## The lowest set bit counts active coordinates

Write \(p^e\Vert P\) and \(r=\omega(P)\). For a unit \(s\) let
\(a_s\) be the number of distinct primes at which \(s\) is a square.
Write \(M=\prod_{p^e\Vert P}p^{\lfloor e/2\rfloor}\). Then
\[
 2N_s=\prod_{p^e\Vert P}
       \left(p^{\lfloor e/2\rfloor}+2[s\text{ square mod }p]\right)-M,
 \qquad 2N_s+1\equiv 3^{a_s}\pmod {4k}.                         \tag{2}
\]
Indeed an idempotent has coordinates 0 or 1. In the zero case the
local square has \(p^{\lfloor e/2\rfloor}\) roots. In the one case
it has two or none by the [local count](fermat-half-square-kernel.md#three-reads-for-one-vector).
Subtract the all-zero choice and pair opposite roots. Each prime
is \(1\bmod 4k\) by the [order of 2](fermat-carry-moment-ranks.md#1-the-block-recursion-and-the-two-lifts),
giving the congruence. The variant counting \(y^3=sy\) on the same
half gives \((3^{a_s}-1)/2\) exactly, since the local zero is then
simple. The quartic version retains the original squaring experiment.

For an individual nonzero idempotent with \(j\) coordinates equal to one,
a positive half-count has lowest set bit \(j-1\). This follows by
multiplying the \(j\) twos and the remaining odd counts, then dividing
by two. Thus the bottom bit sees a single coordinate even when a prime
repeats. In the language of the [Nim counter](fermat-nim-counter.md),
each digit is a Pascal coefficient with a one-bit lower index. On summing the counts, the high divisibility of each
\(p-1\) preserves the ternary evaluation in (2). This is why taking a
low digit **after** the sum is useful here.

## Recovering binary rank from two digits per reading

**PROVED for \(n\ge3\).** At precision eight, (2) gives
\[
\begin{array}{c|rrrr}
a_s\bmod4&0&1&2&3\\ \hline
N_s\bmod8&0&1&4&5
\end{array}
\]
so bits zero and two give \(a_s\bmod4\). Equivalently use the
Pascal coefficients of orders 1 and 4. Put \(d_s=a_1-a_s\bmod4\)
and define
\[
 B(s,t)=\frac{(d_s+d_t-d_{st})\bmod4}{2}\in\mathbb F_2 .
\]
On the local nonsquare vectors \(\eta(s)\) this is exactly
\(\eta(s)\cdot\eta(t)\). Indeed the weight of an XOR is the sum
of weights minus twice the intersection size. The matrix on all
units has rank \(r\) by CRT. Two low contiguous bits of each count
would only give weight parity. These two *separated* bits suffice.
This avoids the missing layer at exponent three that occurs on
setting \(Y=1\) in the [polynomial height pairing](fermat-height-pairing.md#why-only-one-active-prime-coordinate-can-contribute).

For a pivot valid even with repeated primes, use the Jacobi bit
\(j(s)=[(s/P)=-1]\). It is linear on the sign vectors, with
\(j(3)=j(27)=1\). Take the binary minors
\[
 A(s,t)=\det\begin{pmatrix}j(3)&B(3,t)\\ j(s)&B(s,t)\end{pmatrix}.
\]
Then the table has **rank \(r-1\)** and fraction
\(1/2-2^{-r}\) of ones on ordered pairs of units. Its first argument
is projected by \(v\mapsto v+j(v)\eta(3)\) onto \(\ker j\) along
\(\eta(3)\). Uniformity by CRT gives the rank and the fraction,
since a nonzero projection hits half the second arguments.
One can replace 3 by 27 throughout. The first column is the Jacobi
character, so this gives a new binary table. Its nonvanishing as
a table is equivalent to nonvanishing of the
[original anchored table](fermat-height-pairing.md#an-anchored-minor-supplies-a-null-vector),
without asserting that the same entries work. A Fermat number here
cannot be a proper power by the [one-round argument](fermat-nim-counter.md#one-round-already-detects-something-weaker-than-an-odd-marked-cycle).

The choice of column matters. On the auxiliary modulus \(17^2\cdot113\)
the local signs of 3 are \(11\). The ordinary binary pivot \(B(3,3)\)
is zero while \(j(3)=1\). On \(17^3\cdot97\) the old specialization
loses the 17 coordinate, whereas \(B\) has full rank two.

## How a false match would concentrate the prime divisors

Return to \(n\ge33\). The order of 3 modulo \(2^{b+1}\) is
\(2^{b-1}=m\). In fact \(3^2-1\) has valuation three and each
subsequent squaring adds one. Since \(b+1\le n+2\), a match in
(1) implies
\[
                 r\equiv1\bmod m,\qquad a_{27}\equiv0\bmod m .
\]
At a prime the match is automatic by \((3/P)=-1\).
At a composite \(2\le r<k/(n+2)<2m\), using \(p>4k\)
and \(2^l\le2n+4-l\). It follows that
\[
                   r=m+1,\qquad a_{27}\in\{0,m\}.               \tag{3}
\]
So at least \(m\) distinct prime divisors have the **same** quadratic
sign at 3. In the first unknown width the hypothetical false match
would already require 134,217,729 distinct prime divisors.
The elementary factor-count bound alone leaves this possibility open.

All these \(m\) primes are \(1+4kt_i\) with distinct positive
\(t_i\). Since the primes are \(1\bmod4\), reciprocity puts the
\(t_i\) in a single residue class modulo 3. We show this alone
makes their product too large. First there is a shorter proof
if two further readings on the Collatz orbit are retained.

## An elementary version with two extra steps

Suppose \(N_{41},N_{31}\) also take their prime values modulo
\(2^b\). The accelerated odd trajectory is literally
\(27\to41\to31\), dividing \(3x+1\) by 2 and then 4.
At a prime these two counts are \(0,[n\text{ odd}]\). Indeed
for \(n=33,34,35,36\) the residues of \(P\) modulo 41 are
\(38,17,11,19\), all nonsquares. Modulo 31 they are
\(5,17,9,3\) with alternating signs. The lists repeat because
the orders of 2 modulo 41 and 31 are 20 and 5 respectively,
and \(2^n\bmod20\) repeats every four steps for \(n\ge2\).

Now each of \(a_{27},a_{41},a_{31}\) is 0 or 1 modulo \(m\).
Under (3) each sign is constant with at most one exception.
At least \(m-2\) distinct primes have the same triple of signs.
By reciprocity their indices \(t_i\) occupy just
\(1\cdot20\cdot15=300\) classes modulo \(3\cdot41\cdot31=3813\).
In increasing order \(t_i\ge(3813/300)(i-300)\) for \(i>300\),
by counting complete blocks. With \(u=m-302\), these primes have
product greater than
\[
 (4k\cdot3813/300)^u u!>(16.5\,km)^u>2^k+1.
\]
For the first estimate use \(u!>(u/\mathrm e)^u,\ \mathrm e<3\)
and \(m\ge2^{27}\). For the last, \(\log_2(16.5)>4+1/32\),
\(2n-l+4\ge2^l\), and \(m/2^l\ge2^n/(2n+4)^2>10^6\).
These bounds hold from \(n=33\) onward, since \(l\) can increase
by at most one per step. This proves the four-site version.
The arithmetic role of this path is to supply three different
small prime square classes. No assumption on later Collatz steps
enters the proof.

## Removing 41 and 31 by a finite sieve

**PROVED with the stated finite inequalities.** Count the \(t_i\)
from (3) up to \(T\) by \(A(T)\). We will use two bounds
\[
 A(T)\le T/9.6+62501,\qquad A(T)\le T/11.7+2250001 .                     \tag{4}
\]
Here is a self-contained squared-weight sieve. For \(z=2048,16000\)
respectively, let \(\mathcal D\) consist of the squarefree \(d\le z\)
coprime to 6, including one.
With \(\mu,\varphi,\sigma\) the Möbius, totient and divisor-sum
functions put
\[
 G=\sum_{d\in\mathcal D}\frac1{\varphi(d)},\qquad
 \lambda_d=\frac{\mu(d)d}{G}\sum_{\substack{v\in\mathcal D\\d\mid v}}
                          \frac1{\varphi(v)}.
\]
We have \(\lambda_1=1\) and
\[
 L_1=\sum_d|\lambda_d|=\frac1G\sum_{v\in\mathcal D}
                       \frac{\sigma(v)}{\varphi(v)},\qquad
 \sum_{d,f\in\mathcal D}\frac{\lambda_d\lambda_f}{[d,f]}=\frac1G ,
\]
where \([d,f]\) denotes lcm. Indeed the last sum equals
\(\sum_v\varphi(v)(\sum_{v\mid d}\lambda_d/d)^2\)
by expanding the gcd. The inner sum is
\(\mu(v)/(G\varphi(v))\) by Möbius cancellation since
\(\mathcal D\) is divisor closed.

Among the \(t\le T\) in the required class modulo 3 there are
\(X\le T/3+1\) candidates. Each selected prime exceeds 16000.
Thus \(A(T)\) is bounded above by summing
\((\sum_{d\mid 1+4kt,\ d\in\mathcal D}\lambda_d)^2\)
over these candidates. Each lcm imposes one residue class in
this progression. Its count differs from \(X/[d,f]\) by less
than one. The bound is therefore \(X/G+L_1^2\).

The [integer checker](../04-computation/experiments/fermat_fixed_square_counts.py)
rounds each term down in \(G\) and up in \(G L_1\) at scale \(10^9\).
For \(z=2048\) it gives \(G>3.2,\ L_1<250\).
For \(z=16000\) it gives \(G>3.9,\ L_1<1500\).
This proves both parts of (4). The smaller sieve controls the
beginning of the list, where the larger absolute error is expensive.

Order the \(m\) indices increasingly. Write
\(h=m/8,\ D=m/2048,\ E=2250001<m/59\), so \(D\ge62501\).
Use \(t_i\ge i\) up to \(D\), then
\(t_i\ge9.6(i-D)\) through \(h\), and
\(t_i\ge11.7(i-E)\) thereafter. Thus
\[
 \prod_{i=1}^m t_i \ \ge\
 D!\,9.6^{h-D}(h-D)!\,11.7^{m-h}\frac{(m-E)!}{(h-E)!}.
\]
Relative to \(11.7^m m!\), the logarithmic loss divided by \(m\)
is at most
\[
 \frac18\log(39/32)+
 \frac1{2048}\log(9.6\cdot256\mathrm e)+
 \frac1{59}\log 10 < 0.069 .
\]
Indeed the first block loses the factor
\((11.7/9.6)^h 9.6^D\binom hD\) and
\(\binom hD\le(\mathrm e h/D)^D\).
For the second block the ratio is at most \((m/(h-E))^E<10^E\).
The three logarithms are respectively below \(1/5,9,7/3\).
All logarithms in this estimate are natural.

Since \(11.7\exp(-1.069)>4.001\), using
\(\mathrm e<2.719,\ \exp(0.069)\le1/(1-0.069)\), this proves
\[
 P\ \ge\ \prod_i(1+4kt_i)
     > (4k\cdot4.001\,m)^m
     \ge 2^k(1+1/4000)^m>2^k+1.
\]
Here \(16km=2^{2n-l+4}\ge2^{2^l}\). This contradiction
excludes (3), completing (1) with just 1 and 27.

## Controls and the remaining step

**FINITE-EXACT.** The checker evaluates the sieve bounds and the
four positions in the sign period. It directly counts the fixed,
cubic and quartic readings at \(257,65537\) and the auxiliary moduli
\(17\cdot97,\ 17^2\cdot113,\ 17^3\cdot97,\ 17\cdot97\cdot193\).
All prime divisors here are 1 modulo 16, enough for the two-digit
identity. It takes one representative per local sign vector,
all ordered pairs and their products, and also 1 and 27.

    python3 -B 04-computation/experiments/fermat_fixed_square_counts.py

**OPEN.** It would suffice to force a low-bit disagreement in these
two explicit half counts for every \(n\ge33\). The sieve intervenes
only after the count has matched and one assumes compositeness.
The single fixed point at a prime satisfies both masks exactly.

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
sieve D, scale, G lower, G*L upper 623 1000000000 3223518628 748232777544
sieve D, scale, G lower, G*L upper 4865 1000000000 3908656195 5839032212777
wheel 33 (2, 40, 1)
wheel 34 (2, 40, 30)
wheel 35 (2, 40, 1)
wheel 36 (2, 40, 30)
257 counts 1 0 pivot 1 ranks 1 0 hits 0
65537 counts 1 0 pivot 1 ranks 1 0 hits 0
1649 counts 4 1 pivot 1 ranks 2 1 hits 4
32657 counts 20 0 pivot 0 ranks 2 1 hits 4
476561 counts 20 17 pivot 1 ranks 2 1 hits 4
318257 counts 13 4 pivot 1 ranks 3 2 hits 24

82d6a06fc7cad9261a09bdfd7a8a9e672e6ade5a702556a60a687861e91e00c6 fermat_fixed_square_counts.py
958c4a5815fc813b9a54a73c22562aa53c24ede040572ea3a93379a92f9e4e62 stdout
```

</details>
