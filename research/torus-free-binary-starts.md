# An unrestricted binary preparation before the ternary returns

**PROVED with FINITE-EXACT certificates.** Write $H(T)$ for the
number of directed Hamiltonian paths in a tournament. We construct
pairs of strong tournaments of heights $L,L+2$ by reversing **two**
arcs incident to one vertex. They admit every continuation from the
[thirty-order construction](torus-return-digits.md#2-a-thirty-way-ternary-step).
They escape the divisors $d_r=3344\cdot2^r-205$ in a uniform sense.

**Simultaneous escape theorem.** Fix a prime $p\ge5$, choose $N=p$
or $7p$, and put $M=2^i3^l(7p)^k$, with all exponents nonnegative.
For every depth $j\ge0$ there is **one common preparation** such that
every one of the $30^j$ continuations satisfies all of the following.

1. The lower height is $N\bmod M$. The upper height is two more.
   The lower heights are distinct and all boards have the same order.
   Each normalized address $b_{\rm free}/2\bmod 3^j$ of the free blocks retains
   exactly $10^j$ choices.
2. Neither endpoint can be obtained by **any** step-two integral
   linear readout of **any** of the old $K^r MK$ preparations.
3. The lower height is the exact arithmetic mean of three other
   actual lower heights. The three parent residues are
   $L+\{1,2,4\}\bmod7$, a translate of the Fano line $\{0,1,3\}$.
   The same three parents work before and after every continuation.

The total number of vertices is $O((1+j+\log(2M))^2)$. There are
also exact examples in all three classes $383,479,863\bmod864$ and an
infinite synchronized sequence of actual $N,N+2,7N,7N+2$ in §4.

**OPEN.** The theorem leaves $L=N+eM$ with uncontrolled $e$. It
does not imply [Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).
For $p=7$ the congruence assertion still applies, though 7 itself
is excluded by [THM-1370](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md).
Neither the use of two reversals nor imposing a successor is a
requirement of the original problem.

The [prime deficit over all sixteen letters](torus-all-word-prime-deficit.md)
now rules out universal coverage in this family. The
[synchronized starts](torus-synchronized-returns.md) change the
initial boards to preserve exact sevenfold equality under returns.

## 1. Two readings of the same eight vertices

Start with either of the following two lists of outmasks, bit zero
first. The roots are $R=0$ and $t=4$.

    T0  182 204 184 241 226 194 133 0
    T1  182 204 168 241 198 210 133 0

The change reverses $2\to4\to5$. In particular the number of wins
at $t$ stays fixed. Let $T^*$ allow all arcs entering $R$, keeping
existing ones. Take the converse of each digraph. At $t$ measure
$(h,e,u,g)$, the total number of paths, number ending at $t$,
number with the entrance to $t$ free, and number after deleting $t$.
Use a transpose when taking the converse of a digraph with mutual arcs.

| input before converse | $h$ | $e$ | $u$ | $g$ |
|---|---:|---:|---:|---:|
| $T_0$ | 135 | 21 | 231 | 45 |
| $T_1$ | 141 | 21 | 231 | 45 |
| $T_0^*$ | 536 | 94 | 736 | 144 |
| $T_1^*$ | 530 | 90 | 736 | 144 |

The [checker](../04-computation/experiments/torus_free_binary_starts.py)
obtains each row by two path enumerations. The search matched
$(u,g,u^*,g^*)$ first, then required differences $6,-2$ in
$h-e,h^*-e^*$. Only the displayed boards are needed for the proof.
A check of $h$ alone would give the wrong sign in the second pair.

On the converse append a P or K at the fixed root $t$. As in the
[register formulas](torus-return-heights.md), P adds a sink and K a
vertex beating only $t$. The updates are
$$
 P:(h,0,2u,g),\qquad K:(h-e+u,g,2u-g,g).
$$
They also hold on the auxiliary digraph, by the same path partition.
In the original direction every appended vertex already beats $R$.
Thus freeing entry to $R$ commutes with these additions.

Take **any** integer $x\ge0$. Read $V=2x+1$ low bit first, using
P for zero and K for one. The first and last sites are both K.
Take the converse back, root at $R$, and apply MK in the original
direction. M adds a vertex beating only $R$ and moves the root there.
K adds a vertex beating only this moved root.

For the binary statistic use the [common-tail energy](chan-pak-binary-contact-windows.md)
$$
 P(v)=\sum_{a<b}v_a v_b(2^{b-a-1}+[b=a+1]),
 \qquad P(2q+i)=P(q)+i(q+[q\text{ odd}]).
$$
Here $P(v)$ denotes a number and the single letter P denotes an edit.
The weight at distance one includes the extra unit. It makes $P(v)$
even. Summing the K changes gives
$$
                 h_{\rm after}=h-e+uV-gP(V).
$$
Indeed each K at $b$ adds $2^b u$ less the losses from previous
K sites, with the endpoint loss $g$ for an immediately preceding
K. The first site charges $e$ once. Thus, just before MK, the two
ordinary counts differ by 6 and the free-entry counts by $-2$,
regardless of all intervening digits. On ordinary and free counts
$(h_0,u_0)$, MK returns the registers $(h_0+2u_0,h_0,h_0+2u_0,h_0)$.
This gives a step of $6-4=2$.

Write $C=L+1$ for the midpoint and $D=3L-h_0$ for the common scale
using the lower board. Set $y=P(2x+1)/2$. Direct substitution gives
$$
 \boxed{C=2702+3406x-666y,\qquad D=7758+9756x-1908y.}           \tag{1}
$$
The old one-parameter relation $2C+345=3D/4$ is gone. More precisely
$$
 \binom{(L-1)/2}{(D-18)/36}
 =\binom{1350}{215}+
 \begin{pmatrix}1703&-333\\271&-53\end{pmatrix}\binom{x}{y},
 \qquad\det=-16.                                             \tag{2}
$$
The integer pair $(x,y)$ is still constrained by the binary word.
For any modulus the two **unrestricted** coordinates have only
the index-16 lattice restriction in (2).

For connectivity, the first seven vertices in each board induce a
strong tournament and all beat the old sink 7. The last prepended
K is reached from $t$ and reaches all the other prepended sites,
which in turn reach the core. MK gives the old sink a route back
to $R$. Every new site can be reached and can return. Subsequent
MK-ending closed words preserve strong connectivity as in
[the original proof](torus-return-heights.md#3-closing-the-gain-equation-under-iteration).

## 2. Moving the barycentre to the preparation

The [fixed-alphabet gap](torus-fano-children.md#3-the-real-average-is-separated-even-when-it-is-integral)
excludes a nonconstant integer three-parent average among the
thirty-order words at a fixed preparation. We change the preparation
and apply the **same** word to all three parents and the child.
This is possible because every positive return with data $(b,q)$
acts linearly by $(C,D)\mapsto(C+bD,qD)$.

The marks $8=1000_2,\ 9=1001_2$ differ by one bit. In (1) the resulting
change is $(1408,4032)=(11\cdot128,63\cdot64)$. In general
$$
 L(2s+1)-L(2s)=2740-666\lceil s/2\rceil .
$$
At the decimal inputs $1000,1001$ the change is $-163760$.
The child 9 itself has the two-coordinate identity
$$
 (6,2)+(10,2)+(11,8)=3(9,4)
$$
in $(t,P(t))$. Thus high binary blocks $0110,1010,1011$ average to
$1001$ in both readings. One zero of separation from the low word
suffices. When the block sits in the interior one must also match
the reverse reading.

**A reversible eight-bit choice.** Denote by $R_n$ reversal of
exactly $n$ bits, with leading zeros allowed. The three parents
$69,119,205$ average to 131 simultaneously in $t,R_8(t),P(t)$.

| $t$ | $R_8(t)$ | $P(t)$ |
|---:|---:|---:|
| 69 | 162 | 42 |
| 119 | 238 | 110 |
| 205 | 179 | 142 |
| 131 | 193 | 98 |

This is one of exactly three such triples at width eight whose
offsets from the child are $\{1,2,4\}\bmod7$. There are none at
smaller widths. For the finite test, match two vectors to three
times the proposed child vector less the third parent, requiring
distinct parents in increasing order.

With a zero separating the block from each neighboring word, all
cross terms of $P$ use either its forward value or its reverse value
linearly. This follows by factoring $2^{b-a-1}$ across the gap.
Thus any number of separated copies may be averaged independently.
For $h$ such sites the average over all $3^h$ parent choices is
the all-child reading, by successively averaging one site at a time.
To keep the displayed low bit in (1), use these as blocks in $x$
with a low spacer as well.

For actual Fano lines take
$$
 x_t=t\,2^{m+1}+u,\quad 0\le u<2^m,\qquad
 y_t=P(2u+1)/2+P(t)/2+(2^m+R_m(u))t.                         \tag{3}
$$
The formula follows by the same split with one intervening zero.
If $R_m(u)\equiv3\bmod7$, the three offsets of $L_t$ from $L_{131}$
are $4,2,1\bmod7$. Indeed $3406\equiv4$ and $666\equiv1$ there,
so the coefficient of $t$ reduces to $-R_m(u)$. The energy term
is essential. Every short ABBJJ block has $14\mid b$ and common
scale multiplier $Q=25366448111847648$. Both the integer average and
the Fano line survive every common concatenation. In particular
AB versus BA still changes the midpoint by $42D$ at the scale
just before that exchange.

In the [golden exponent labels](torus-dihedral-quintic.md) the
three-parent operation was defined modulo the number of sites.
Here an actual arithmetic average exists **before** reduction.
Section 4 gives a prime child with the literal line $\{0,1,3\}$.

## 3. Escaping every old divisor at once

Here is the proof of the simultaneous escape theorem. The two
quantifiers to retain are **all** $r$ and **all** continuations of
a given length. Write $t=131$ in (3) and sample the $m$ bits of
$u$ independently and fairly.

### Two estimates for these bits

**Joint distribution.** There are absolute $\delta,\eta>0$ such that
for $1\le n\le2^{\delta m}$, the distribution of
$$
            (x_t\bmod n,\ y_t\bmod n,\ R_m(u)\bmod7)
$$
differs from uniform by $O(2^{-\eta m})$ in total variation.

Indeed take a nontrivial additive character. If its $y$ coefficient
is nonzero, (3) leaves a character of $P(2u+1)/2$ of conductor
between two and $n$, times linear phases on individual bits.
Apply [the mixed-modulus bound (4)](chan-pak-binary-contact-windows.md#a-uniform-estimate-including-mixed-moduli)
with ordinary quadratic coefficient zero, using $m$ consecutive
free bits and changing sign if necessary. This gives $2^{-c m}$
for some absolute $c>0$ when $m\ge C\log(2n)$. If the reverse
coefficient $h\bmod7$ alone remains alongside a forward coefficient
$a/n$, the product has factors $|\cos(\pi z_i)|$ with
$z_i=a2^i/n+h2^{m-1-i}/7$. For $h\ne0$, $2z_i-z_{i+1}$ is a
nonzero seventh modulo one. At least one of each disjoint pair has
distance at least $1/21$ from the integers. This also gives exponential
decay. The forward character alone has mean at most $n/2^m$ in
absolute value by removing whole periods. Sum the Fourier bounds over
at most $7n^2$ characters, choosing $\delta$ sufficiently small.

**Large moduli.** For every fixed $\lambda>0$, any odd
$q\ge2^{\lambda m}$, any $z$ and any integer $b$, one has
$$
               \Pr[C+bD\equiv z\bmod q]\ll 2^{-c_\lambda m}.     \tag{4}
$$
By (1) this amounts to a linear form $A x_t-B y_t$ with
$A=3406+9756b$, $B=666+1908b$. The common odd divisor of $A,B$
divides 9 by the determinant $-1152$. If $g=\gcd(B,q)\ge\sqrt q$,
reduce modulo $g$. This leaves a single forward residue modulo at
least $g/9$, with probability at most $9/g+2^{-m}$.

Otherwise $q/g>\sqrt q$. Choose two runs of
$h=\lfloor\min(m/4,\lambda m/5)\rfloor$ free bits with at least
one site between, and fix all other bits. The low run read backward
and the high run read forward give independent integers $U,V$ in
$[0,2^h)$. The only interaction in $y_t$ is $2^aUV$ for some
$a\ge0$, by the gap formula. If a fraction $\rho$ of the array
satisfies the congruence, two independent rows and two independent
columns give four successes with probability at least $\rho^4$
by Cauchy–Schwarz twice. Subtraction around this rectangle gives
$$
               q/g\mid(U-U')(V-V').
$$
Since $2^{2h}<q/g$ for large $m$, at least one coordinate repeats,
of probability at most $2^{1-h}$. This proves (4) uniformly in
the frozen bits and in the size of $b$.

### Setting the target and excluding the short divisors

Use a fixed prefix of $i$ short ABBJJ blocks before the $j$ free
blocks. Let $b_0$ be the coefficient of $D$ in the prefix midpoint.
Every resulting coefficient $b$ equals $b_0\bmod 2^i$ since
$2\mid Q$. To set the lower height modulo $2^i$, fix $y=0$
there, and solve
$$
 C+b_0D\equiv N+1\pmod{2^i}
$$
for $x$. After division by two the coefficient $1703+4878b_0$ is
odd. Use either lift to specify $x\bmod2^i$, with no condition if
$i=0$.

Choose a cutoff $R$ below and put
$$
 W=\operatorname{lcm}(3^l(7p)^k,d_0,\ldots,d_{R-1}),\qquad
 F=2^i W .
$$
Impose $D\equiv0\bmod W$ and a midpoint $C\equiv C_*\bmod W$ as
follows, working at the full prime powers in $W$.

* At $7,p$ set $C_*=N+1$. At every prime other than $3,7,p$
  set $C_*=0$.
* At 3 match $N+1\bmod3^l$. Choose a lift so that none of
  $2C_*+4e+345s$ for $e=-1,0,1$, $s=\pm1$ vanishes modulo
  $3^{l+2}$. At most six of nine lifts are forbidden. If $W$ uses
  fewer powers, reduce this lift to the required precision.

The determinant in (2) is a unit modulo $W$. To set $D=0$ one
can set the second coordinate of (2) to $-1/2\bmod W$ even at
three. The first coordinate is $(C_*-2)/2$. Thus we may choose a
single class of $(x,y)\bmod F$ satisfying everything. Add the
reverse condition $R_m(u)\equiv3\bmod7$. Call this event $E$.
All $30^j$ continuations hit the requested residue on $E$.

By the [old factorization (4)](torus-return-digits.md#6-a-density-obstruction-at-quotient-zero),
if either endpoint can also occur in that family, an old midpoint
must be one of $C+bD+2e$, and for some $s=\pm1$,
$$
                     d_r\mid 2(C+bD)+4e+345s .                \tag{5}
$$
The six possibilities account for both positions within each pair.
On $E$ a necessary condition is that $g_r=\gcd(d_r,W)$ divide
$2C_*+4e+345s$.

Here is the arithmetic reason to test the decimal modulus
$1001=7\cdot11\cdot13$ and its variant $1729=7\cdot13\cdot19$.
Every $d_r$ is coprime to $5,7,11$ by reduction of the powers.
Outside $3,7,p$ the allowed prime powers divide one of
$345,341,349$, hence their product is one of $1,23,31,349$.
At $p\ne7$ the extra divisor must divide one of
$|2N+2+4e+345s|$. Reducing first modulo $p$ leaves, for
$e=-1,0$, only the possibility $p=347$ after excluding seven.
At $e=1$ the possibilities are $13,113$ from $351,339$.
For $p=347$ or $113$ the valuation is at most one by size.
At $p=13$ the relevant dividend is $2N+351=13(2N/13+27)$
whose second factor is 29 or 41. Consequently
$$
 g_r=3^a c,\quad 0\le a\le l+1,\quad
 c\in\{1,23,31,349\}\{1,347\}
       \ \cup\ \{1,31,349\}\{1,13,113\},                     \tag{6}
$$
where juxtaposition means all products. The second set omits 23
because $e=1$ leaves $341$ or $349$ away from $p$.

For $r<R$ one would have $g_r=d_r$. The following finite check
excludes equality for **all** $r,a$. The sequence $d_r$ has period
dividing 12 in each modulus. The powers of three have periods dividing
30 and 18 respectively. Intersect the twelve residues with each
$c\langle3\rangle$ for the fourteen possible $c$.

| modulus | surviving $c$ |
|---:|---|
| 1001 | 31, 113, 3503, 4537, 121103 |
| 1729 | none |

The change of one prime matters. Both 11 and 19 divide 3344,
so one obtains a constant coordinate in either case. The powers of
three compatible with the other two coordinates change. This
calculation uses the decimal block idea in the supplied images.
The [bilayer calculation](torus-bilayer.md) uses the original
three moduli simultaneously to distinguish a finite set of addresses.

### The remaining divisors

For $r\ge R$ compatibility implies $g_r\le G=349\cdot347\cdot3^{l+1}$
by (6). Let $m$ be sufficiently large with $\log_2 F\le\epsilon m$
for a small absolute $\epsilon$. The joint distribution estimate
gives $\Pr(E)\ge1/(14F^2)$. For $d_r\le2^{\delta m/2}$ apply it
again modulo $\operatorname{lcm}(F,d_r)$, with $\epsilon<\delta/2$.
Under the uniform law conditional on $E$, the two coordinates lift
independently in their classes modulo $F$. In (5) the factor two
is a unit and $\gcd(A,B,d_r)\le9$, so the conditional probability
for one sign and position is at most
$$
                   9G/d_r+O(F^2 2^{-\eta m}).
$$
Indeed adding independent multiples of $F$ to the coordinates
generates a subgroup of index at most $9g_r$ modulo $d_r$.
For $d_r>2^{\delta m/2}$ apply (4) before conditioning and divide
by $\Pr(E)$, obtaining $O(F^2 2^{-c m})$ for absolute $c>0$.
Only $O(m+i+j+1)$ indices need checking because the left side
of (5) grows exponentially in $r$, while its nonzero right side
has $O(m+i+j+1)$ bits. The dividend is odd.

For example take $R=40+6j+2l$. The sum of the main bounds over
all words, positions, signs and $r\ge R$ is at most
$$
            6\cdot30^j\,9G\,2^{1-R}/3139<1/4.
$$
Since $\log F=O(\log(2M)+R^2)$, take
$m$ a sufficiently large absolute constant times
$(1+j+\log(2M))^2$. This makes the sum of the exponential errors
less than $1/4$ as well. A positive fraction of the conditioned
words works **simultaneously**. In fact at least $2^m/(28F^2)$
choices of $u$ work. These are labelled preparations. The $30^j$
different heights from any one of them follow from base-$Q$
uniqueness. Section 2 gives their common three-parent construction.
The fixed prefix merely shifts the starting scale for the free
ternary digits. This proves the theorem.

## 4. Exact zeros, a synchronized ray and its failure boundary

**An exact Fano child.** Take $m=11,u=329$. Its eleven reversed
bits give $3\bmod7$. At the four addresses in §2 one obtains

| $t$ | $x_t$ | $L$ | $L\bmod7$ |
|---:|---:|---:|---:|
| 69 | 282953 | 815582925 | 3 |
| 119 | 487753 | 1405883081 | 1 |
| 205 | 840009 | 2421227641 | 0 |
| 131 | 536905 | 1547564549 | 6 |

The last count is prime. Its sevenfold multiple is realized exactly by
$$
 7\cdot1547564549=1757\cdot1030861+2\cdot3031\cdot1488243 .
$$
Use the [one-edge join with binary ports](torus-eleven-wedge.md#6-both-prescribed-lanes-on-the-finite-examples).
For an odd port $v>1$ its height is $f(v)=v-P(v-1)$. The join
realizes $f(v)f(w)+2vw$. The checker independently evaluates $f$
by weighted inversions and checks primality by trial division.
The same two constructions realize the following exact targets.
For each row neither $p$ nor $7p$ is available from the old linear
reads, checked directly by increasing $d_r$ until it passes the
absolute values of the dividends.

| $p\bmod864$ | $x$ | prime $p=L(x)$ | $7p$ | ports $v,w$ |
|---:|---:|---:|---:|---|
| 383 | 1792 | 5507519 | 38552633 | 145, 106207 |
| 479 | 1708 | 5133503 | 35934521 | 11, 1228877 |
| 863 | 4495 | 12403583 | 86825081 | 37, 826609 |

**Both counts on the new boards.** Already $L(301)=857411$ is
prime and $L(1996)=7L(301)$. At $x=1$ the pair is $5441,5443$,
both prime. For an infinite family, use the
[separated-word idea](chan-pak-common-tail-spliced-sevenfold-rays-all-odd-classes.md)
with a common low word. Write $x=t2^r+u$, $0\le u<2^{r-1}$.
Equation (3) gives
$$
 L(t2^r+u)=L(u)+A_r(u)t-333P(t),
 \quad A_r(u)=3406\cdot2^r-666(2^{r-1}+R_{r-1}(u)).
$$
For fixed $u$, $A_r$ doubles at each next step. Consequently
$$
 L(7t2^r+u)=7L(t2^r+u)
 \iff 6L(u)=333(7P(t)-P(7t)).                               \tag{7}
$$
Choose $u=1406,t=28031$. Here $L(u)=4092237$, $P(t)=27888$ and
$P(7t)=121482$. Equation (7) holds. For every $n\ge0$ use $r=n+12$
to obtain both lower counts
$$
              N_n=333915082850\cdot2^n-5194467,\qquad 7N_n
$$
and both successors. The first term $333909888383$ is prime.
This proves infinitely many exact integer pairs. The number of
prime terms is unknown.

**Why the sevenfold equality fails under common continuations.**
Along this ray $D(7t2^r+u)-7D(t2^r+u)=14472$. Thus an identical
positive return of coefficient $b$ produces a discrepancy of
$14472b$ from the desired sevenfold ratio. More generally no two
fixed starting addresses can retain that ratio for two distinct
coefficients $b$. Otherwise both $L(z)=7L(x)$ and $D(z)=7D(x)$
would hold. Substituting (1) forces
$$
           z-7x=-555/8,\qquad y_z-7y_x=-3033/8 ,
$$
which are nonintegral. The failure comes from the index-16 lattice.
The universal congruence theorem permits different preparations
for $p$ and $7p$.

## 5. What a proof at a prescribed height still requires

For a positive return coefficient $b$ the exact equation for the
lower height $N$ is
$$
 (1703+4878b)x-(333+954b)y=(N-2701-7758b)/2,\qquad
                        y=P(2x+1)/2 .                       \tag{8}
$$
Write the first two coefficients as $A,B$ and the right side as $Z$.
Their gcd divides 288 by elimination, and $A$ is odd and prime to
three. Hence the gcd is one. For $Z>0$ the linear equation alone
with $0\le y\le x$ has exactly the candidates
$$
 x\equiv A^{-1}Z\bmod B,\qquad Z/A\le x\le Z/(A-B).
$$
The count is $Z/(A(A-B))+O(1)$, and the strip is necessary since
$0\le P(v)\le v$ by the recurrence. A solution on the **actual**
graph in (8) remains to be forced. In particular the ten choices
per digit cost a large real factor $Q$ per level. Reading more
digits at a fixed $N$ eventually even makes $Z$ negative.
The [signed contraction example](torus-signed-contraction.md)
exhibits the analogous loss of control of the integer error.

The relevant [research protocol card](../00-navigation/META-PATTERNS.md#separate-local-support-from-bounded-height-coverage)
is to separate local support from bounded-height coverage. The old
clock was a hostile example even after congruence lifting. The
reverse binary reading and the second root allow genuine escape,
and (8) measures the remaining loss. No claim of full coverage
or of a new general solution to Collatz follows.

**Replay.** Run `python3 -B 04-computation/experiments/torus_free_binary_starts.py`
from the repository root. The [output](../04-computation/experiments/torus_free_binary_starts.txt)
covers both core profiles, direct expanded checks for $0\le x<16$,
all odd energy inputs below $2^{13}$, the three-parent tests,
the full finite cofactor screen, and the exact prime and sevenfold
witnesses. The distribution estimate uses the earlier proved
mixed-modulus lemma, independently of these finite checks.
