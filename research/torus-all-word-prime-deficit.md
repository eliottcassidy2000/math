# A prime deficit over every word in the sixteen return letters

**PROVED.** Start from the [two-arc family](torus-free-binary-starts.md)
with any nonnegative binary address. Allow the empty word and arbitrary
finite concatenations of the following sixteen distinct return letters,
without any restriction on their order or digits.

* Both [short and long triples A, B, J](torus-return-digits.md#2-a-thirty-way-ternary-step).
* Every signed letter of [BINARY, TERNARY and SWAPS](torus-return-heights.md#4-binary-choices-and-a-ternary-correction).

Count a prime $p$ as hit if either $p$ or $7p$ occurs at either
endpoint, with the address, word and sign chosen after seeing $p$.
Among primes in **any fixed reduced residue class** and any fixed
window $cX<p\le dX$, $0\le c<d$, the upper relative density is

$$
 \boxed{<0.0568\quad\text{including the empty word},\qquad
        <0.00167\quad\text{for nonempty words alone}.}
$$

This includes the classes modulo 63, all three formerly missing
classes modulo 864, and their compatible intersections.
The ten choices per ternary digit, $42D$ swaps and binary Fano averages
whose child is another address in this family are included. Thus the
universal intersection assertion for these lines is **REFUTED**.
[Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17)
remains **OPEN**. Other cores, other returns and combinations producing
new heights outside the family are unrestricted by this result.

## 1. Exact small failures

Here $y_*(x)=P(2x+1)/2$ for the binary statistic
$P(0)=0,\ P(2x+j)=P(x)+j(x+[x\text{ odd}])$ for $j=0,1$.
Both displayed triples in each row satisfy the linear equation
$2701+3406x-666y=N$, with $x/2<y<x$ and $y\ne y_*(x)$.

| class mod 864 | prime $p$ | $(x,y,y_*)$ for $p$ | $7p$ | $(x,y,y_*)$ for $7p$ |
|---:|---:|---|---:|---|
| 383 | 742559 | 262,229,180 | 5197913 | 1723,1011,1606 |
| 479 | 831647 | 295,264,279 | 5821529 | 1954,1256,1243 |
| 863 | 596159 | 211,188,189 | 4173113 | 1366,724,966 |

**FINITE-EXACT.** Neither target is hit at either endpoint for any
word in these examples. The bound in §2 excludes all words of length
at least two. The [checker](../04-computation/experiments/torus_all_word_prime_deficit.py)
exhausts the remaining addresses at lengths zero and one and checks
the positive control $857411,7\cdot857411$.

The [paired join](torus-synchronized-returns.md#4-recovering-the-targets-missed-by-all-sixteen-letters)
realizes every one of these six integers on other tournaments.

## 2. Cost of all the words

Write $(\sigma,b,M)$ for a word acting on midpoint and scale as
$(C,D)\mapsto(\sigma C+bD,MD)$, where $\sigma=\pm1$.
Thus $M$ is the product of its letter scales. On the two boards
$D=3H-g$ with $0\le g\le H$ before and after the word.
Averaging the resulting bounds for the two heights gives
$1/3\le C/D\le1/2$, also for the output. Consequently
$$
                 M/3-1/2\le b\le M/2+1/2.
$$
For the empty word take $(1,0,1)$. Substituting $P(2x+1)$ in
[the exact midpoint formula](torus-free-binary-starts.md#1-two-readings-of-the-same-eight-vertices)
gives each height in the form
$$
 F(x)=k+(h+t)x-hP(x)-h[x\text{ odd}],\qquad
 \begin{cases}
 k=2702\sigma+7758b\pm1,\\
 h=333\sigma+954b,\\
 t=2740\sigma+7848b.
 \end{cases}
$$
Here $\gcd(h,t)=1$ since it divides
$|333\cdot8802-954\cdot3073|=576$ and $h$ is odd while
$h+t$ is prime to three. For a nonempty word $M\ge78$ gives
$t\ge2616M-6664\ge2500M$ and $k\ge2586M-6582\ge2500M$.
Also $0<h<k$ and $P(x)+[x\text{ odd}]\le x$ by induction.
Hence in every case $F(x)\ge2500M(x+1)$.

The checker evaluates each return on two basis vectors. Over the
sixteen letter scales $m$ it gives
$$
 S=\sum m^{-1}<0.025328,\qquad S'=\sum m^{-1/2}<0.277 .
$$
Thus $\sum_{w\ne\varnothing} M_w^{-1}=S/(1-S)$, and similarly
with exponent $1/2$. The total number of candidate presentations
with $F(x)\le7dX$ and $M>(\log X)^4$ is
$O_d(X(\log X)^{-2})$ by the latter sum. There are only
$O((\log X)^2)$ remaining words. For each of them $k,h,t$ are
$O((\log X)^4)$.

## 3. Uniform sieve with a fixed congruence

Here we justify extending the [reversal energy sieve](chan-pak-reversal-energy-sieve.md)
to growing coefficients, fixed even moduli and the target $7p$.
Write $\mu(h,t)=\log(1+h/t)/h$. For either $T=1,7$, any fixed
reduced class $a\bmod s$, and $0<\delta<\theta<1/10$, we claim
a cost of at most
$$
 \left(\frac4\delta+o(1)\right)\mu(h,t)
 \frac{(d-c)X}{\varphi(s)\log X}
$$
for primes $p$ in the class and window with $F(x)=Tp$, up to
$O(X^{1-\xi})$ for some fixed $\xi>0$. Both estimates are
uniform over the remaining words. For primes above the sieve cutoff we may count presentations.

**Distribution.** Choose $\eta>0$ with $10\theta<1-2\eta$.
On any free interval of $n=\lfloor(1-2\eta)\log_2 X\rfloor$ digits
of $x$, use the integer
$$
 H'=(F-1)/2=(k-1)/2+(1703\sigma+4878b)x-hP(2x+1)/2.
$$
For every $D\le X^\theta$ with bounded 2-part, every residue of $H'$
has probability
$$
 D^{-1}+O(D^{-1}\tau(D)X^{-\gamma})                         \tag{1}
$$
for some $\gamma>0$. Here $\tau$ counts divisors. It suffices by
Fourier inversion to bound a primitive character of denominator
$q\mid D$, $q>1$, by $O(q^{-1}X^{-\gamma})$ in absolute mean.

Set $Q=q/\gcd(q,h)=2^v Q_o$ with $Q_o$ odd. If $Q=1$ the
linear coefficient is a unit modulo $q$ by coprimality above,
so the mean is at most $q2^{-n}$ by deleting complete periods.
If $Q>1$ is bounded use
[the mixed digit bound (4)](chan-pak-binary-contact-windows.md#a-uniform-estimate-including-mixed-moduli)
for $-P(2x+1)/2$ with arbitrary unary phases. In both cases $q$
is at most a constant times $(\log X)^4$.

For large $Q_o$ use the sixth-moment argument in §§3–4 of the
reversal energy sieve, with $r=\lfloor\log_2 Q_o\rfloor$,
$N=2^r$, $j=\lfloor n/r\rfloor\ge10$. The odd phase has unit
coefficient on $P$ modulo $Q_o$. Fixed bits outside the free
interval give only unary phases and constants. To see why a bounded
dyadic part is harmless, first fix the leading leftover bits,
then the first $v+1$ bits of every $r$-bit block in high-to-low
order. The dyadic phase of $P/2$ has interactions only at distances
at most $v+1$, since at distance $a\ge2$ the coefficient is $2^{a-2}$.
It now splits across individual blocks, including unary terms.
It can therefore enter the arbitrary block phases of that argument.

The block operator has at most the original support and is renormalized
by $2^{v+1}$. Its sixth trace moment is at most
$2^{6(v+1)}192(401/640)^r$. Indeed restricting the summation
digits leaves the same cancellation over the starting state and
only removes possible surviving sextuples in the absolute bound.
The initial row norm costs at most $2^{(v+1)/2}N^{-1/2}$,
offsetting the terminal norm $\sqrt{2Q_o}$. Thus, for any
$1/9<\lambda'<\log_2(640/401)/6$ and sufficiently large $r$,
the mean costs $O(2^{-\lambda'(j-1)r})$ uniformly in the fixed bits.
Since $(j-1)r\ge9n/11$ and $j-1\ge9$, this saves a fixed power
of $X$ beyond $Q_o^{-1}$. The factor $q/Q_o\ll_s(\log X)^4$
can be absorbed by shrinking the power. This proves (1).

**Window and sieve.** The address covering in §5 of the same proof
now has total length
$$
 L=T(d-c)\mu(h,t)X+O(X^{1-\xi_0})
$$
for a fixed $\xi_0>0$. Indeed for $J=2^{\lfloor\eta\log_2 X\rfloor}$
fix the low digits $u=x\bmod J$ and replace $F$ by
$(x-u)(h+t-hR_\infty(u))$, where
$R_\infty(u)=\sum_{i\ge0}u_i2^{-i-1}$.
The error is $O((\log X)^5(J+X/J))$ by
$P(x)=xR_\infty(x)+O(\log(2+x))$. The slope is at least $t$.
Rounding out to free blocks costs $O(J2^n)$ sites in total.
Replacing the mean reciprocal slope by its integral costs
$O(X/J)$ sites by monotonicity.

Write $s_0=s/\gcd(2,s)$. For squarefree $f\le X^\delta$ coprime to
$2s$, impose $F\equiv Ta\bmod Ts$ and $Tf\mid F$. This is a
single residue for $H'$ modulo $Ts_0 f$, even when $7\mid sf$.
By (1) the count is
$$
 L/(Ts_0 f)+O_s(LX^{-\gamma}\tau(f)/f).
$$
Apply the square weight of §5 of the reversal energy sieve to
$F/T$ on this progression, supported on squarefree indices
up to $z=X^{\delta/2}$ coprime to $2s$. That proof gives
$L/(Ts_0 G)$ plus a power-saving error, with
$G\ge(\varphi(s)/(2s_0))\log z+O_s(1)$.
Small primes below $z$ cost at most $z$ when counting distinct
primes. This proves the stated cost. The factor $T$ in the window
cancels against the prescribed multiple.

## 4. Conclusion

Sum over words and both targets and endpoints. Divide by the prime
count in the progression using the
[CITED prime number theorem in progressions](https://dlmf.nist.gov/27.12#E8),
then let $\delta$ tend to $1/10$ from below. The total upper
relative density is at most
$$
 160\left(\frac{\log(3073/2740)}{333}+
           \frac{S}{2500(1-S)}\right)<0.0568 .
$$
For nonempty words the second term alone, including its factor 160,
is below 0.00167. The mechanism is the summable cost of the return
scales even after admitting every ordering. Escaping this proof
requires changing the available profiles or leaving this one-address
model. Merely increasing precision within it cannot suffice.

**Cost of the ten-way recursion.** Require a contiguous run of $j\ge1$
short ABBJJ blocks somewhere in the return word. Give each block all
30 permutations and allow arbitrary words on either side. With
$Q=25366448111847648$ the same bound becomes
$$
 \frac{160}{2500(1-S)^2}\left(\frac{30}{Q}\right)^j .
$$
Indeed one sums $1/M$ separately for the left context, the prescribed
run and the right context. Additional occurrences can only overcount.
Even at $j=1$ the bound is below $8\cdot10^{-17}$. A prescribed
normalized residue for the run replaces $30^j$ by $10^j$ when fixed
independently of the prime. Even if the digits depend on the prime,
requiring a depth tending to infinity arbitrarily slowly gives relative
density zero by applying the bound for every fixed $j$.

**Replay.** Run

    python3 -B 04-computation/experiments/torus_all_word_prime_deficit.py

The [output](../04-computation/experiments/torus_all_word_prime_deficit.txt)
records the finite checks. The upper bound for the logarithm uses
the alternating series through degree five. The analytic estimate
uses the cited and linked results above.
