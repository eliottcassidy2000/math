# Prescribing a binary address inside the old forbidden interval

**PROVED with FINITE-EXACT inputs.** For every sufficiently large
prescribed prime there are two nested physical brackets at the same
integer $V$. The inner bracket can be placed in **any specified
dyadic subinterval** of the old gap down to an inverse-power scale.
The left root stays fixed. This constructs the partners and the
exteriors together. It need not extend a previously frozen partner.

**OPEN.** The target between the brackets still needs to be attained.
[Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17)
requires the exact scalar zero. The distinction matters even when a
whole residue ring is covered.

## What changes

Use the [corrected bridge](torus-port-bridge.md). Its twelve-flip
version has a four-part grid. In its compensated version, changing
$W$ and neutral counters alone forces $b_-+j(b_+-b_-)/576$.
Even quite long local replacements have a
[restriction from the reversed suffix](torus-exterior-grid.md).
Here we change **both** the ordinary and two-cover factors of the body.
The factor multiplying the reversed prefix is decisive. A body with
ordinary factor $1+2^t$ acts trivially on the low $t$ bits, then
writes a controlled correction in the following bits. This preserves
the exact free register and allows two different congruences for the
leading switches.

Write $(a,c)$ for the paired left port, $(b,V)$ for the arithmetic
right partner. A physical port records the ordinary height and the
height with every entrance at the mark permitted. A paired port also
has a board scaling both by seven. The
[one-edge join](chan-pak-prime-port-matching.md#a-port-and-a-scale)
uses the linear form $ab+2cV$. We require

$$
 ab+2cV=p,\qquad b\equiv V\equiv1\pmod{1597^2},\quad
 b\equiv1\pmod{27},\quad b+4V\equiv5\pmod7 .
$$

Put $m=1597^2$, $K=189m$, $K_p=189\cdot1597^{\lfloor\gamma\sqrt{\log p}\rfloor}$
for small fixed $\gamma>0$. Take $\delta$ as in the bridge, fix
$0<\epsilon<\delta/4$, and take the power of two
$100p^{1/2+\delta}\le Z<200p^{1/2+\delta}$. We use scales
$T=2^t$ and $T'=T2^k$ with

$$
 p^{\epsilon/32768}\le T\le p^{\epsilon/16384},
 \qquad T'\asymp p^{\delta-\epsilon}.
$$

**Quantifiers.** Prescribe a normalized ternary address extending
23 modulo 27 at any allowed depth $8\le j\le c_0\log p$ of the
bridge. There are $>p^{.629}$ distinct primitive paired left ports.
For each left port, prescribe a binary cell of length $2^{-h}$
contained in $(.40,.50)$ with
$10\le h\le(\epsilon/65536)\log_2 p$. There are $\gg p^\delta$
distinct primitive arithmetic partners for this cell, with $54Z<V<57Z$
odd, $V\equiv62Z\bmod13$, and $y=b/V$ satisfying

$$
 Ty-I\ \text{in the prescribed cell},\qquad
 .40<T'y-I'<.50 ,
$$

where $I=\lfloor Ty\rfloor$ and $I'=\lfloor T'y\rfloor$. They have
the seven-input Fano presentations of the
[vector theorem](torus-vector-fano.md). Each has two paired physical
brackets at the **same** $V$,

$$
 b_-<\widetilde b_-<b<\widetilde b_+<b_+ ,
 \qquad b_\pm\equiv\widetilde b_\pm\equiv b\pmod{2M}.
$$

Choose either $M=K_p/27$ for twelve flips within each bracket
or $M=K_p$ for at most 54 flips. The partners can depend on this
choice. Changing brackets can change order. The inner errors satisfy

$$
 0<|\widetilde b_\pm-b|\ll p^{1/2+\epsilon},\qquad
 0<\left|\frac{\widetilde b_\pm-b}{2M}\right|
      \ll\frac{p^{1/2+\epsilon}}{M}.
$$

For example choose the cell of numerator 29297 at $h=16$.
Its closure lies strictly inside $111691<F(Ty-I)<111711$ for
$F=249856$. Both inner endpoints then lie in the old excluded
interval for large $p$. The same holds for any finer cell inside
this one. A local replacement at the original exterior cannot give
either endpoint subject to the two register requirements.

## 1. A factor preserving the first bits

For tagged bodies use $g,f,P,R$ with $R=Q_*$ in the
[ordinal rules](../05-knowledge/results/chanpak_core_offsets_and_fiber_grammar_20261114/ORDINAL_SELECTOR.md).
Under concatenation $g,f$ multiply and

$$
 P_{AB}=P_A f_B+g_A P_B,\qquad R_{AB}=R_A g_B+f_A R_B .
$$

The paired 29 attachment gives $V=49f+13(g+R)$. Write $U_t(z)$
for $t$ singleton tags with $R=z$ and
$P=2^t-1-\operatorname{rev}_t(z)$. Its first ten tags fix the low
ten bits of $z$.

Use the transitive order on $t+2$ vertices with the extreme comparison
reversed, fully tagged. Denote this body by $J_t$. Its factors are

$$
 g_*=1+T,\qquad f_*=4T+2(3^t-1).
$$

Indeed there is one increasing order, and using the reversed comparison
splits the $t$ interior positions arbitrarily between the two sides.
For the ordered two-cover sum start with $2^{t+2}$ splits. On each
side containing both endpoints and $i\ge1$ interior vertices add
$2^i$. At $i=0$ there is no change. These are symbolic factors,
independent of any node-tiling inventory.

We need an admissible $t$ with $f_*$ coprime to the left coefficient
$a$. Section 5 gives the sieve. For now take $t$ a multiple of
the least common multiple of $\ell-1$ over

$$
 \mathcal P=\{3,5,7,13,17,19,23,37,41,61,1597,109961\}.
$$

Thus $g_*$ is 2 modulo each of them and $f_*$ is 4, except that
$f_*\equiv2\bmod3$. This fixed progression is very sparse.

## 2. The two exteriors and the common mesh

Use the bridge letters $W$ (raw), $B$ (wrapped), $C$ (neutral)
and fully tagged guards $H_{17},H_{37}$ with factors $(23,272)$
and $(23,296)$ from the [primitive alphabet](chan-pak-primitive-port-growth.md).
In order $W,B,C$ have $g=65$ and $f=F,L,976$ with $L=999424$.
Take

$$
 r=\lfloor(\epsilon/32)\log_L p\rfloor,\qquad
 n=\lfloor(\epsilon/32)\log_{976}p\rfloor .
$$

Let $d$ be an odd integer in $[1,1023]$ to be specified in §3.
Take bounded $u\ge v\ge0$ and use

$$
 \begin{aligned}
 X&=W B^r C^n H_{17}^u,\\
 X'&=W B^r C^n H_{17}^{u-v} H_{37}^v J_t^d,\\
 D&=f_X=F L^r976^n272^u,\qquad A=g_X=65^{1+r+n}23^u,\\
 D'&=f_{X'}=D(37/34)^v f_*^d,\qquad
 g_{X'}=A\lambda,\qquad \lambda=(1+T)^d .
 \end{aligned}
$$

Powers denote ordered slots, permitting the independent choices of
the bridge. Switching never changes $R_X,R_{X'}$. The two bodies are

$$
 U_t(q) X U_s(z),\qquad
 U_{t+k}(q') X' U_{s'}(z'),\qquad q'=q+Tw,\quad 0\le w<2^k.
$$

Here $q$ is a complementary bit reading, unrelated to the left scale.
Take $k$ so $T'\le p^{\delta-\epsilon}<2T'$. Calibrate the two
total $f$ products to within relative error .001 of $Z$ and equal
to $Z$ modulo 13. For the second relative to the first the ratio is
$2^{k+s'-s}(37/34)^v f_*^d$. Take $v$ a multiple of 12, fix
$k+s'-s\bmod12$ for the residue and choose $v$ from a bounded
set to make the ratio within .0004 of 1. The multiples of
$12\log_2(37/34)$ modulo 12 are dense by irrationality, hence a
finite net suffices. Then choose bounded even $u\ge v$ and $s$
as in the bridge using $\log_2(272)$ to calibrate the first product
within .0004. Both final suffixes are long since
$D=p^{\epsilon/16+o(1)}$ and
$f_*^d\le p^{.101\epsilon}$ eventually. In particular
$D'\ll p^{.17\epsilon}$.

The progressions for $V$ have steps $13TD,13T'D'$ respectively.
The first reads

$$
 V=49 TD2^s+13\big((1+q)A+T R_X+TDz\big)
$$

and the second uses primes on the body parameters, $A\lambda$
in place of $A$. Each progression covers the full desired interval
$[54Z,57Z]$ up to its mesh, since $0<g+R\le f$ on the part
preceding the final suffix. Both first terms involving 49 agree
modulo 13 and vanish modulo the gcd of the unscaled meshes.
This gcd is $TD_0$ with $D_0=D/17^v$, since $k\ge v$ and
$17\nmid f_*$. Set $\mu=(\lambda-1)/T$. Thus the progressions
agree modulo the required gcd exactly when

$$
 \lambda w\equiv (R_X-2^k R_{X'})A^{-1}
                  -\mu(1+q)\pmod{D_0}.                    \tag{1}
$$

Indeed $\gcd(A\lambda,D_0)=1$. The lcm of the two steps is
$13T'D'17^v$. In particular the entire new odd part costs at
most a constant times $D f_*^d$ and not two independent copies of $D$.

## 3. Choosing the inner address

Write $I=P_{U_t(q)}$. Fix its high ten bits to 522,
so $q\equiv702\bmod1024$. Require the last tag to be zero,
i.e. the top bit of $q$ is 1. Then $.509<I/T<.511$.
The more precise prefix reading is

$$
 I'=2^k I+2^k-1-\operatorname{rev}_k(w).
$$

The top $h$ bits of $I'-2^k I$ are equivalent to a prescribed
$w_0=w\bmod2^h$. The first one of these bits is zero, so $w_0$
is odd. This is where the choice of half-interval enters.

There are enough powers of two in $D_0$ to include $2^h$ since
$16\mid976$ and $4n>h$ eventually. Also $k,t>h$. Now
$\lambda\equiv1$ and $\mu\equiv d\bmod2^h$. The first block of
$X$ has $R=15210$, $g=65$ and $1024\mid F$, so
$R_X/A\equiv15210/65=234\bmod1024$. First choose $d$ by

$$
 703d\equiv234-w_0\bmod1024 .
$$

This gives a unique odd $d$ in the stated range. It only uses the
requested ten bits, so can be fixed before the calibration in §2.
Now solve
$d(1+q)\equiv R_X/A-w_0\bmod2^h$. This agrees with the ten
low bits already fixed on $q$. Equation (1) will therefore give
the requested $w_0$. For the old excluded band the ten high bits
are 457, the complementary reading is 433 and only **seven**
copies of $J_t$ are needed.

To see the old grid miss directly, use the formula in the bridge
for its normalized height. Any permitted old replacement has

$$
 F(Tb'/V-I)=53711+193j+65P_U/f_U+o(1),\qquad j\in\mathbb Z ,
$$

with $U$ the old tail after $W$. In the raw case the possible
$j$ are restricted to multiples of 144. The last variable term
belongs to $[0,65]$. But $111691=53711+193\cdot300+80$
and the upper endpoint replaces 80 by 100. Since $T/T'\to0$,
the same strict gap holds for both inner points for any request
in the interior cell given in the statement.

## 4. Keeping both leading congruences at once

Use the [eight-block lift](torus-swap-lift.md) before forming
the left port. The $42DQ^i$ shifts in the notation of the
bridge give $a+2c\equiv p\bmod m$ after the moving root. We use
$\gcd(a,2c)=1$, $a,c$ units at three, $a\equiv1,c\equiv4\bmod7$,
and $a$ coprime to $13\cdot17\cdot37\cdot61\cdot f_*$.
The last additional sieve is in §5. The calibrated real interval
of the bridge includes all slopes used here.

As there, parametrize $ab+2cV=p$ by $(b_0-2c l,V_0+a l)$.
The three target conditions at $m,27,7$ determine one class of
$l\bmod K$, even if $a$ is a nonunit at 1597. Fix any lift to
$l\bmod K_p$. This gives $V\bmod aK_p$ before either prefix
is chosen.

On each body prescribe independently the leading difference to
vanish modulo $M$. If $U$ follows $W$, it is

$$
 111168 V_U-13e_*g_U,\qquad
 (M,e_*)=(K_p/27,104284)\quad\text{or}\quad(K_p,104256).
$$

The second includes the fourteen neutral edits. It suffices to
prescribe $V_U$ modulo $K_p/27$ in the first case or $K_p/9$
in the second, dividing the coefficients by nine only in the
second case. Since

$$
 V=TFV_U+13\big(65(1+q)+T(15210-F)\big)g_U,
$$

this determines $q$ in the same odd modulus. The analogous formula
determines $q'$ with $T'$ and the new $g_U$. All inversions are
of units since $g_*$ too is a unit at $3,7,1597$.

Choose $q$ in its prescribed interval, modulo $2^h$ as in §3,
and in this odd class. This is possible since $T/2^h$ grows as
a positive power of $p$. Then choose $w$ by (1), imposing the
second odd condition on $q+Tw$. Require the top bit of $w$ to
be 1 so that the second prefix also ends in an untagged singleton.
The number of choices is
$\gg2^k/(D K_p)$ since $D_0$ is coprime to $K_p$.
These are still free to position the real target.

For each such $w$, take $.40<T'y-I'<.50$. The corresponding $V$
interval has length $\asymp Z/T'$ by differentiation of
$p/(ay+2c)$, and lies inside $[54Z,57Z]$. The joint step from §2
is coprime to $aK_p$. We obtain

$$
 \gg\frac{Z}{(T')^2 D f_*^d aK_p}
      \gg p^{1.8\epsilon}
$$

integer solutions per $w$, since $Z/a\asymp p^{2\delta}$.
The intervals are disjoint and $2^k/(DK_p)\gg p^{\delta-1.1\epsilon}$.
Thus even a single $q$ and one lift suffice for the multiplicity
claimed. Each pair is primitive since its gcd divides $p$ and $V<p$.
All $b$ are odd and $V$ is odd by the first tag. Distinct left
ports give disjoint partners since $ab\equiv p\bmod2V$ determines
$a$ in $(0,2V)$.

For each such solution apply the corrected bridge's geometric
exchanges to the $r$ wrapped sites separately in the two bodies.
The $Z_*$ coefficient is a unit modulo 1597 in each case, by
the leading prescription and the respective residues 1200 and 198
in the bridge. At fixed precision the 30 adjacent pairs suffice
after the neutral choice. In the growing version $r\asymp\log p$
allows enough pairs at cost $O(\log^2(2K_p))$ for small enough
fixed $\gamma$. The neutral count handles 189 on the lower side,
and both branches agree modulo $2M$. The neutral depth is
$\asymp\log p$, and a positive proportion of the wrapped sites
may still be left free. All of this takes place at fixed $V$.

For clarity the slope estimate remains uniform on the enlarged
alphabet. Write $\mathcal D=P-E-PR/f$ as in the
[exterior bound](torus-exterior-grid.md). Every individual letter
has $|\mathcal D|\le3f$. Concatenation adds these defects divided
by their respective $g$'s with an additional bounded error per
letter, by the ordinal identity. Thus the error in $b'/V=P/f$
is $O(g(f_*+\log p)/Z)$ on the new body, and smaller on the old
one. Here the number of $J_t$ blocks is bounded and
$g\le D f_*^d\ll p^{.17\epsilon}$. This error is $o(1/T')$.
After each prefix the possible continued slopes of $W_0,W_1$
lie in $(.21,.22)$ and $(.65,.67)$ before this error. Thus both
brackets are strict, each lies inside its own prefix cell, and
the inner one has width $O(Z/T')$. The flip distances follow
from the same local comparisons and the neutral correction of
the bridge. Both seeds remain strong after attachment because the
first tagged singleton receives every other body vertex in the
converse and reaches the mark.

## 5. Sieve for the extra factor

It remains to support $f_*$ on acceptable primes. The subtlety is
that $a$ is selected by a neutral counter with only logarithmically
many trials. We first choose $t$ without reference to this counter.

Put $N=\log p$ and $J=\operatorname{lcm}_{\ell\in\mathcal P}(\ell-1)$.
Take $t=Ji$ uniformly on the interval in the statement. This gives
$\asymp N$ consecutive indices $i$, with a very small fixed constant.
For all sufficiently large primes $l\le N^2$,

$$
 \Pr(l\mid f_*)\ll_J(\log l)^{-1/2}.
$$

Indeed with $X=2^J$, $Y=3^J$ the equation is $2X^i+Y^i=1\bmod l$.
In an interval of $H=\lfloor\log l/(2J\log 3)\rfloor$ consecutive
indices, two hits at distance $1\le d_1<H$ determine $X^i,Y^i$
uniquely, since $1<X^{d_1}<Y^{d_1}<l$. Also $X^i$ is distinct
throughout the interval. Every distance occurs at most once, so
there are $O(\sqrt H)$ hits. Cover the full range by these blocks,
including the final partial block.

The series $\sum_{l\ {\rm prime}}1/(l\sqrt{\log l})$ converges.
For instance each dyadic interval $(x,2x]$ at integer $x\ge2$
has at most $x\log4/\log x$ primes by the central binomial
coefficient. Prime factors above $N^2$ contribute $o(1)$ to the
sum of reciprocals since $\log f_*=O(N)$. Consequently for a
sufficiently large **fixed** $B$ there exists an allowed $t$ with

$$
 \sum_{l\mid f_*,\ l>B,\ l\ {\rm prime}} 1/l<1/20.
$$

Take $B$ above $\mathcal P$. On the left use the
[vector theorem's primitive construction](torus-vector-fano.md#4-realizing-the-centers-by-paired-tournaments).
For each prime up to $B$ outside $\mathcal P$ add fixed congruences
to its (8), with left input $v=1$ and $h$ chosen to avoid $a=0$
in that field. This is possible since the two coefficients of $a$
are $u_0$ and $3u_0+1$. These primes are units for every letter
factor and for 26. Thus the fixed-modulus Fourier estimate and
counter progression there apply verbatim, with finitely many possible
target residue lists. Within $\mathcal P$ the new $f_*$ has no
odd prime factor. Add 37 to the exclusions 17 and 61 for $a$,
using the same first guards, which also give a unit $v$ at 37.

For $l>B$ dividing $f_*$, when $u_0=0\bmod l$ the coefficient of
$v$ is 1. In this case one must avoid $l\mid v$ **before** the
neutral count. By the vector theorem's character estimate, conditional
on the enlarged fixed residues the chance of any such divisor of
$v$ up to the number $k_0$ of free left blocks is at most
$1/20+o(1)$. The remaining primes require care.
Indeed $l\le f_*\le p^{O(\epsilon/16384)}$ may be exponential,
so a separate argument is needed below. For $u_0\ne0\bmod l$ a
single class of the neutral counter is lost. The total reciprocal
loss from those classes is at most $1/20$ and the total endpoint
cost is $O(k_0/\log k_0)$ by the factorial bound.

For the large divisors $l>k_0$, vary only the initial tag of each
of the first $s=\min(k_0,\lfloor c\log l\rfloor)$ free left blocks, for small
fixed $c>0$. Their changes in $v$ are a common unit times
$F_0^i G_0^{s-1-i}$, with $s$ the number of varied blocks and
$F_0>G_0$ the fixed coprime block factors. The subset sums are
distinct integers by reducing a signed relation modulo $F_0$,
then dividing inductively. Their spread is less than $l$ for
small $c$ before multiplying by the common unit. Hence the
probability of $l\mid v$ is at most $2^{-s}$ before conditioning
on the enlarged fixed residues. Split at $l=k_0^D$ with $D$ a
sufficiently large fixed integer (local notation for this split).
For $l\le k_0^D$ the original Fourier estimate applies uniformly,
with the same $O_D(\log k_0)$ short-run bound. For $l>k_0^D$
the distinct subset sums give probability at most
$O(k_0^{-3})$ after taking $D$ large, even after conditioning
on the prescribed fixed residues, whose probability is bounded
below. The union cost is $o(1)$.

Thus we can retain positive density while also keeping the original
reciprocal sum for the odd prime divisors of $v$ at most $3/4$.
Indeed its conditional mean is at most
$\sum_{n\ge3}n^{-2}+o(1)<.4$, so the discarded fractions sum
to less than one. The total counter loss is bounded by

$$
 3/4+1/17+1/37+1/61+1/20+o(1)<1 .
$$

The existing decoder, size calibration and moving root now give
the same $>p^{.629}$ left ports with all additional exclusions.
This completes the proof of the two-bracket construction.

## 6. One more polynomial modulus inside the old gap

The construction also permits the
[synchronized 5-adic and 13-adic address](torus-saturated-errors.md)
on the inner bracket. For this refinement take
$\epsilon<\delta/10000$ and use the compensated choices.
Prescribe **any** first $j_0$ switch bits on the inner body,
$1\le j_0\le\lfloor r/3\rfloor$, starting at its raw switch.
On the selected side, still with $\gg p^\delta$ partners for
the given left port and binary cell, we can further require

$$
 65^{j_0}\mid e,\qquad
 e=(\widetilde b_\pm-b)/(2K_p).
$$

The other side need only satisfy the original precision. The
maximum extra factor is
$p^{(\epsilon/96)\log_L65+o(1)}$ and the input prime is still
prescribed, independently of both strings.

**Cost of prescribing the new prefix.** In §4 take $w$ modulo
$D_0(K_p/9)$ and fix its top bit. We can additionally prescribe
$I'\bmod65$. Indeed $I'=2^kI+2^k-1-\operatorname{rev}_k(w)$.
For a character at nonzero frequency $j/65$ on the reversal and
any frequency on $w$, the bit phases in reverse order have
$2t_{i+1}-t_i=3j2^i/65$ modulo one, up to a common sign.
Thus in each disjoint adjacent pair of free bits some phase has
distance at least $1/195$ from the integers. Independence gives
absolute normalized character mean at most
$\cos(\pi/195)^{\lfloor(k-1)/2\rfloor}$. By direct interval
counting the prescribed class of $w$ alone has probability
$1/(D_0(K_p/9))+O(2^{-k})$. The cosine bound is little-oh of
this probability, since $k\ge .99\delta\log_2 p$ eventually,
$-\log\cos(\pi/195)>10^{-4}$, and $D_0 K_p\le
p^{\epsilon/16+o(1)}$. Fourier inversion gives a positive fixed
fraction for each value of $I'\bmod65$.

**Targeting the same partner.** Let $A_*$ denote the inner prefix
up through the $j_0$ chosen bits. Its ordinary factor is $65^{j_0}$,
the remaining tail has ordinary factor divisible by $65^{j_0}$,
and the two-cover factor $f_{A_*}$ is a unit at 5 and 13.
The identity in §1 of the synchronized-address note gives
$\widetilde b_\pm/V\equiv P_{A_*}/f_{A_*}\bmod65^{j_0}$
when $V$ is a unit. This holds independently of all later choices.
The fraction on the right is $(I'+\beta)/T'$ with $\beta$
fixed by the switch string and denominator prime to 65.
Choose $I'$ modulo 13 so
$aP_{A_*}/f_{A_*}+2c\equiv p/(62Z)$ there, and modulo five so
this expression is nonzero. This is possible by $13\nmid a$ and
$\gcd(a,2c)=1$.

In the left solution parameter $l$ impose
$f_{A_*}b-P_{A_*}V\equiv0\bmod65^{j_0}$. The step is a unit.
This guarantees $V$ is a unit and gives exactly the required
$V\bmod13$. No earlier $l$ prescription overlaps this one.
The joint mesh of §2 shares only the factor 13 with $aK_p65^{j_0}$
by the sieve, and its reading there agrees. Hence the loss per
$w$ is at most a factor $65^{j_0}\le p^{\epsilon/96}$, comfortably
inside both power margins in §4. The remaining wrapped positions
suffice for the geometric correction by reducing $\gamma$ if
necessary. This proves the claimed synchronization.

The error has a prescribed sign because the leading switch bit
was fixed. It is divisible by a growing product, yet its size
bound is larger still. An actual zero needs a further operation
that changes the position within the final bracket. Compare the
[exact word-selected examples](torus-exterior-hits.md) and
[iteration to growing depth](torus-changing-tail.md).

## Exact test and remaining issue

The [replay](../04-computation/experiments/torus_exterior_address.py)
checks the bit prescriptions, determinant of the small linear
system, both mesh congruences and the endpoint exclusions.
It works with register identities only. For the joined outputs the
common integer error is $e=(\widetilde b_\pm-b)/(2M)$, giving
$p+2aMe$ and $7p+14aMe$. The two intervals make $e$ smaller
but have endpoints bounded away from zero on their own scales.
A theorem placing a physical point at the centre still needs
information within the last prefix cell.

Run from the repository root with standard Python 3.

    python3 -B 04-computation/experiments/torus_exterior_address.py

Compare the [expected arithmetic output](../04-computation/experiments/torus_exterior_address.txt).
The finite mesh checks use formal target residues. They exercise
the CRT coupling independently of the asymptotic size calibration.
