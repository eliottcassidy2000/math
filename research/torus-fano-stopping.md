# Two exact Fano averages in a fixed ternary address

**PROVED with FINITE-EXACT seeds.** There is an arithmetic stopping
theorem with five inputs. It keeps both rooted coordinates integral,
matches a growing power of three on every input, and synchronizes the
sevenfold counts. **OPEN** is the tournament construction for the
last two averages. In fact the stronger proposal to stop at a single
input from this family for every prescribed prime is **REFUTED**.

The starting point is the [exact synchronized return](torus-synchronized-returns.md).
Its four starts have matching scales, whereas the
[previous two-switch pair](torus-free-binary-starts.md#4-exact-zeros-a-synchronized-ray-and-its-failure-boundary)
could lose the ratio immediately. The [all-word deficit](torus-all-word-prime-deficit.md)
makes the integer quotient essential. Here we free an entire binary
word *after* matching four registers. For a prescribed answer we allow
several such words and retain their average register vector. This
retains more information than the scalar height.

## 1. Statement

A height is the number of directed Hamilton paths of a tournament.
Call $(H,7H)$ physical if both are heights. At a Fano average the
three odd inputs average to an odd integer $C$ and their residues
are $C+\{1,2,4\}$ modulo seven, a translate of the difference set
$\{0,1,3\}$. Their sevenfold multiples average to $7C$, with all
residues now zero. The address always refers to the chronological
[short ABBJJ returns](torus-return-digits.md#2-a-thirty-way-ternary-step),
with coefficient $b$ and scale $Q^j$ after $j$ blocks as in §2.

There are absolute $c,\delta>0$ with the following properties.
Take any sufficiently large odd $N$, any $3\le j\le c\log N$, and
**any** $j$-block word with $b/2\equiv23\bmod27$. Set $M=3^j$,
$A=1+2b$. One can choose one of two paired seeds and a binary width
$m$ depending only on $N,j$. Write $X=2^m\asymp N/A$.
For this word there are
$$
                    \gg \frac{X^4}{A M^9}
$$
ordered five-tuples of binary addresses with physical pairs
$(H_i,7H_i)$, all by strong tournaments of order $O(\log N)$,
satisfying
$$
 C=\frac{H_3+H_4+H_5}{3},\qquad
 N=\frac{H_1+H_2+C}{3}.                                      \tag{1}
$$
Both are Fano averages. Each input satisfies $H_i=N+2M e_i$
for an integer $e_i$. Thus
$$
 3e_1+3e_2+e_3+e_4+e_5=0 .
$$
The sevenfold errors vanish in the identical combination. Both
averages have **integral** coordinates $(h',u')$ before the final
edits, with odd $h'$. Each input itself supports at least
$c\log N$ further levels of Fano averages with **all nodes physical**,
using the same return. We count addresses, allowing height collisions.

Except for $O(T^{1-\delta})$ odd integers in $[T,2T]$, simultaneously
for every such word and $j$, even **one** Fano average of three
physical pairs suffices, with $\gg X^2/(A M^5)$ ordered triples.
In particular the exceptional set has relative density zero among
primes by the [prime number theorem](https://dlmf.nist.gov/27.12).
The binary addresses may depend on the word. There are $1000\cdot
30^{j-3}$ words here and $10^j$ even after prescribing the full
compatible ternary address modulo $3^j$.

**Extra simultaneous precision.** One may also choose any
$1\le d\le N^c$ coprime to seven and require every input height
to be $N\bmod 2Md$. The two lower bounds then lose factors $d^4$
and $d^2$ respectively. The exceptional set may be taken common
to all these choices. Thus a growing part of the modular precision
can be chosen independently of the ternary digits. Taking $d=N$
is outside the assertion. Indeed the inputs at the selected widths
are positive and below $3N$ by (2)–(3) and the intervals of §5,
so congruence modulo $2N$ would already force every input to equal
$N$, contradicting the Fano residues.

**Limitation.** Even allowing every width and all these words at
every depth $j\ge3$, the upper relative density of primes $p$ with
a *single* input $H=p$ or $7p$ is below $10^{-27}$ (§6).
Thus local physical replacements that always return to an address
in this family cannot suffice. Neither the last two means in (1)
nor the one mean in the almost-all statement are asserted physical.
The [Chan–Pak conjecture, 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17)
concerns the individual heights.

## 2. Exact input and the swap

At a marked vertex let $h,e,u,g$ count paths in the original
tournament, those ending at the mark, all paths when entrances to
the mark are free, and paths after deleting the mark, respectively.
Use these seed boards, with outmasks in vertex order starting at zero.

| outmasks | mark | $(h,e,u,g)$ |
|---|---:|---|
| 54 44 24 49 34 4 | 5 | $(29,11,31,13)$ |
| 238 220 184 240 225 66 132 32 | 7 | $7(29,11,31,13)$ |
| 118 92 120 113 32 66 16 | 4 | $(41,13,41,13)$ |
| 486 476 504 465 481 330 128 288 64 | 6 | $7(41,13,41,13)$ |

The [register edits](torus-return-heights.md) are linear. Append
one sink P, then the $m$ bits of $0\le x<X$ low first, using P for
zero and K for one. K adds a vertex beating only the mark.
The updates are $(h,0,2u,g)$ and $(h-e+u,g,2u-g,g)$. Write $R_m(x)$
for reversal including initial zeros and
$$
 P(x)=\sum_{a<d}x_a x_d(2^{d-a-1}+[d=a+1]).
$$
This even statistic is distinguished from the sink edit by its
argument. On the unscaled seed the two registers are now
$$
 h'=h+2u x-13P(x),\qquad u'=2u X-13R_m(x).                    \tag{2}
$$
Indeed each K subtracts 13 from the new free register, propagated
by doubling, and the preceding K costs a further 13 in $h$ at
adjacency. The initial P kills $e$. Apply MK, where M acts like K
and moves the mark to the new vertex. The registers become
$(L,h',L,h')$ with $L=h'+2u'$, $D=3L-h'$. This also restores strong
connectivity. The old strong core reaches every added site, and
every preparation site beats the M vertex which returns to the old
mark. The final K also beats M.

On this plane the three short letters act by
$(L,D)\mapsto(L+bD,qD)$ with $(b,q)=(28,78),(30,82),(81152,219922)$.
They preserve strong connectivity as checked by the rooted edits.
The 30 orders of ABBJJ give scale
$Q=78\cdot82^2\cdot219922^2=25366448111847648$.
Coefficients compose by $b_{vw}=b_v+q_v b_w$ in chronological order.
The normalized one-block coefficients give ten representatives of
each residue modulo three and $v_3(Q)=1$. The change BA to AB at
the start of block $i$ adds $42D Q^i$ to the height and seven times
this to the other height. It preserves the address modulo 27 from
$i=2$ onwards. The swap acts linearly on every average in (1), but
retaining a fixed numerical target after a swap can require new inputs.

All 30 block coefficients are divisible by seven. The 1000 three-block
words at address 23 have $A\bmod13$ equal to $5,12,1$ with counts
$600,300,100$. Since $13\mid Q$ this never changes on extension.
Put $B=1+3b$. Thus $(A,B)=1$, $13\nmid A$, $3\mid A$, $3\nmid B$.
From the smallest and largest block coefficients, summing geometrically,
$$
 .726 Q^j<A<.742 Q^j,\quad 1.49<r=B/A<1.5,\quad
 H=L+bD=A h'+2B u'.                                           \tag{3}
$$
The paired seed gives exactly $7H$ throughout.

## 3. A physical recursive replacement

In a ten-bit window use the following four addresses.

| role | value | reversal | $P$ |
|---|---:|---:|---:|
| child | 769 | 515 | 386 |
| parent | 674 | 277 | 180 |
| parent | 707 | 781 | 538 |
| parent | 926 | 487 | 440 |

The bottom three average to the first in **each column**. Insert
the window starting at bit $s\ge1$ with a zero on each side. Every
interaction with exterior bits in (2) is linear in the window value
or its reversal, so the average survives in both registers.
All reversals agree modulo seven. Writing $l=x\bmod 2^s$, the
change of $H\bmod7$ is therefore
$$
       a\,\Delta x_{\rm window}+\Delta P_{\rm window},\qquad
       a=2u\,2^s+R_s(l)\pmod7 .
$$
Indeed $7\mid b$ and $-13\equiv1$. The lower cross term is
$R_s(l)x_{\rm window}$ and the upper cross term uses the reversal.
At $a=6$ the offsets are $1,2,4$ in some order.

Partition the bits low first into groups of 15. After any past, the
first three bits of the next group can force $a=6$ for a window
preceded by one zero, since their reversed three-bit value enters
with coefficient two. Require that zero, the child and the final
zero. The conditional probability of success is at least $2^{-15}$.
Other replacements leave the required residues unchanged, so one
may branch recursively at each successful group. If $S$ is the
number of successes then
$\mathbb E 2^{-S}\le(1-2^{-16})^{\lfloor m/15\rfloor}$.
Consequently all but $O(X^{1-\delta_0})$ inputs admit at least
$c_0 m$ levels for some absolute positive $c_0,\delta_0$.
Each node has an actual binary word, with both counts physical.
The congruence to $N$ modulo $2M$ is required at the five inputs,
not at every descendant of this replacement.

**FINITE-EXACT paired stop.** In the first seed take $m=50$ and
$x=716902385692689$. The groups at $s=4,19,34$ are simultaneously
usable. Before the returns the scale is $D=451151937365860256$.
Here are two full prime roots of depth-three physical trees.

    ABJBJ JBBJA BAJJB
    2727209627772890174134634947448209824733334618634472267841524571089
    ABJBJ JBBJA ABJJB
    2727209627772902366597388157321992246993024832579284393182611282897

Both normalized addresses are 23 modulo 27. The second count exceeds
the first by $42D Q^2$. The root tournaments have 209 vertices,
their sevenfold partners 211. In each tree there are 40 paired
nodes, including 27 leaves. The replay uses full Lucas primality
certificates, rechecks the rooted registers by subset path counts
on small boards, and checks every displayed branching by the edit
recurrences. This exhibits the stronger outcome at two individual
primes, with no coverage inference.

## 3a. A finite stopping result modulo the Moore label prime

**PROVED with FINITE-EXACT arithmetic.** Put $p_0=1597$, the
[branch-pair label prime](../05-knowledge/results/moore57_energy_20261227/NORMS.md#what-these-phases-mean-for-a-graph).
The assertions about return words need no Moore graph. For every
$j\ge5$, fix **every ternary digit** of $b/2\bmod 3^j$ and prescribe
any one residue of $b\bmod p_0$. The number of words is between
$$
                  29\cdot10^{j-5}\quad\text{and}\quad104\cdot10^{j-5}.
$$
In particular if $p_0\nmid D$, one can prescribe $H\bmod p_0$ and
automatically get the synchronized residue at $7H$. At three blocks
the address 23 achieves just 746 residues. Each of its three lifts
$23,50,77\bmod81$ achieves 1592. Five is the first sufficient length.

For the finite calculation reduce the normalized coefficient modulo
$3^k p_0$, starting with mass one at zero. At step $i$ translate the
current counts by $Q^i b_v/2$ for each of the 30 blocks $v$ and sum.
At $k=5$ all 388071 classes occur, with minimum 29 and maximum 104.
For $j>5$ first take any of the $10^{j-5}$ prefixes with the required
low digits. Subtract the prefix and divide by $Q^{j-5}$, removing
the exact power $3^{j-5}$ first in the ternary coordinate. The two
remaining conditions prescribe exactly one class in the five-block
table. This proves the bounds.

**A swap has a specific geometric action.** In the cited labeling,
an unordered branch pair corresponds to $42^t\bmod p_0$, with midpoint
$t\bmod57$ and half-distance $1+(t\bmod28)$. The 1596 exponents
give every pair since $(57,28)=1$ and 42 has order 1596.
Label the *difference* $42D Q^i$ for a nonzero scale modulo $p_0$.
Since $Q=287=42^{384}\bmod p_0$, moving the swap forward by one
adds 42 to the midpoint and 20 to the zero-based half-distance
modulo 57 and 28 respectively. The period is $1596/(384,1596)=133$.
It visits the product of 19 midpoints and seven half-distances
exactly once. Moving seven blocks adds nine to the midpoint and
restores the half-distance. This is the first positive shift induced
on **all** labels by a branch permutation. Indeed a permutation
adding a constant to every midpoint must be a rotation by that
constant, by subtracting two pair equations, so it fixes distances.
Here $28\mid384i$ first at $i=7$. No automorphism of a Moore graph
is implied. The [six-site matching bound](torus-56-moore.md)
addresses the separate question of compatibility on its leaves.

**Higher powers using only swaps.** Freeze any prefix including
the three address blocks. With an additional
$$
         \sum_{a=0}^{k-1}\big(133(2^a-1)+13\big)
$$
blocks one can prescribe $H\bmod p_0^k$ whenever $p_0\nmid D$.
Here the extra ternary digits are free. Thirteen consecutive powers
$1,Q,\ldots,Q^{12}$ have subset sums covering all residues modulo
$p_0$. Twelve have only 1581. Also
$Q^{133}\equiv1+614p_0\bmod p_0^2$.
At level $a$ use a fresh interval of the indicated length starting
at index $s$. For each $0\le t<13$ the coefficient polynomial
$$
                Z^{s+t}\prod_{i=0}^{a-1}(Z^{133\cdot2^i}-1)
$$
has signs $\pm1$ on its support by unique binary expansion, and
the 13 supports are disjoint by residues modulo 133. On each
support use BAJJB or ABJJB to implement the positive or the
negative part as two alternatives. The change in height is the
displayed polynomial at $Q$ times $42D$. Each factor has valuation
one by the binomial theorem. Thus at level $a$ the 13 independent
differences divided by $p_0^a$ are a common unit times the 13
powers of $Q$ modulo $p_0$. Initialize all sites first, then set
the digits low to high. No lower digit is disturbed. Every change
is multiplied by seven in the paired tournament.

This finite modular stop has a high cost in actual height. In
particular a nonzero return of this length cannot serve as a
bounded correction to a target of size $p_0^k$ as $k$ grows.
The next argument instead adjusts the binary preparation and
allows an exact integer average.

## 4. Distribution at integer resolution

Use $Y=(H-1)/2$, $U=(h'-1)/2$, $V=AX$, and $e(t)=\exp(2\pi i t)$.
Let $x$ be uniform and put
$$
 \Phi_l(\theta)=\mathbb E e(\theta Y+lU/M),\qquad 0\le l<M.
$$
Here $\theta$ runs over the unit circle. We prove, with small
absolute $\epsilon>0$, $R=X^\epsilon$ and $A,M\le X^\eta$ for
sufficiently small $\eta>0$, the bounds
$$
 \int|\Phi_l|^4\ll X^{-1}\log^4(2X),\qquad
 \int_{\mathcal D_l}|\Phi_l|^s\ll X^{-1-\xi}\quad(s=5,6),       \tag{4}
$$
where $\mathcal D_l$ is the whole circle for $l\ne0$ and
$\|\theta\|>R/V$ for $l=0$. The exponent $\xi>0$ can be kept
fixed as $\eta$ decreases. The same estimates hold with a fixed
positive constant multiplying the cutoff.

**The main term.** With independent uniform $t,s$ on $[0,1]$,
write $g$ for the density of
$$
                   (2r+t)(u-13s/2).
$$
It is positive in the interior of
$[2r(u-13/2),(2r+1)u]$, continuous jointly with $r$ there by
integrating the conditional uniform density in $t$ over $s$.
With the positive Fourier sign, $|\widehat g(\tau)|\ll(1+|\tau|)^{-1}$
by the same conditioning. Moreover
$$
           \Phi_0(\tau/V)=\widehat g(\tau)+O(|\tau|X^{-1/2}).    \tag{5}
$$
Indeed $P(x)=xR_m(x)/X+O(m)$ by expanding the product and summing
the geometric weights on and below the diagonal, plus the adjacency
correction. The leading $\lfloor m/2\rfloor$ bits of $x/X$ and
$R_m(x)/X$ are independent. Couple to $t,s$ by keeping these bits,
which costs $O(X^{-1/2})$ in the normalized value.

**A bound away from small rational neighborhoods.** Put
$G=13A$ and $\beta=G\theta+13l/M$. Split the bits into a low
block of length $\lfloor(m-1)/2\rfloor$, one conditioned bit and
a high block. Their respective ranges have sizes $J,1,J'$ where
$J'=J$ or $2J$. The mixed part of $P/2$ is exactly the reversed
low value times the high value. This is why one spacer suffices.
Cauchy–Schwarz in the low variable, followed by geometric summation
in its reversal, gives
$$
 |\Phi_l|^2\ll J^{-1}+J^{-1}\sum_{d=1}^{2J}
                  \min(1,1/(J\|\beta d\|)).
$$
Choose a reduced Dirichlet approximation
$\beta=a/q+\lambda/J^2\bmod1$ with $q\le J$, $|\lambda|\le J/q$.
The last bound is
$$
 \ll \frac{\log(2J)}J+
               \frac{\log(2+|\lambda|)}{q(1+|\lambda|)}.         \tag{6}
$$
For details, group $d$ by the centered residue $i$ of $ad\bmod q$.
At $|i|\ge4$ the distance is at least $|i|/(2q)$ as the displacement
is at most $2/q$. Harmonic summation gives the first term.
In each remaining class, after multiplication by $J$, one has
$O(J/q)$ points spaced by $|\lambda|q/J$ over length $O(|\lambda|)$.
Only boundedly many translates of the nearest integer are needed.
Summing the capped reciprocal distances outward from the nearest
point gives $O(1+J\log(2+|\lambda|)/(q(1+|\lambda|)))$ before
division by $J$. For $|\lambda|\le1$ use the count directly.

The map to $\beta$ preserves uniform measure. Raise (6) to $s/2$
and integrate the first term once. For the second, overcount by
all rationals of denominator $q$ with measure $d\lambda/J^2$ each.
At $s=4$ the denominator sum is harmonic and the $\lambda$ integral
converges. At $s=5,6$ the part with $q>R$ or $|\lambda|>R$ costs
$O(X^{-1}R^{-1/3})$ including the first term. This follows by
summing $q^{1-s/2}$ and integrating the tail of the displayed
logarithmic power.

**Eliminating the remaining centers.** When $q,|\lambda|\le R$,
write $\theta=\theta_0+\lambda/(GJ^2)$ with
$G\theta_0+13l/M=a/q\bmod1$. The denominator of $\theta_0$ divides
$GMq$. Freeze the bottom and top $\lfloor m/4\rfloor$ bits.
On the remaining interval the detuning phase is constant up to
$O(R X^{-1/4})$ by the product approximation used in (5).

At the center write $z=A\theta_0+l/M$. If $13z$ is nonintegral,
use the [mixed digit bound (4)](chan-pak-binary-contact-windows.md#a-uniform-estimate-including-mixed-moduli)
on $-P(x)/2$, with ordinary quadratic coefficient zero. The reduced
denominator is $q$ and all other bit terms are unary. This gives an
absolute power saving when $\epsilon$ is small. If $13z$ is integral
the phase is linear, with bit coefficients
$$
             t_i=uz\,2^i-13B\theta_0\,2^{m-1-i}.
$$
For $z$ nonintegral the difference $2t_{i+1}-t_i=3uz\,2^i$
has order 13 modulo one, since $13\nmid 3u$. In each disjoint pair
one coefficient has distance at least $1/39$ to an integer. The
cosine product saves a fixed power. For integral $z$ the forward
term vanishes. The denominator of $\theta_0$ divides $AM$, coprime
to $13B$. A nonintegral $\theta_0$ therefore gives a nontrivial
geometric progression on the reversed free bits, of normalized
size $O(AM X^{-1/2})$ since $AM$ is odd. The only surviving case
is $l=0,\theta_0=0\bmod1$.

All nonprincipal centers thus have size $O(X^{-\kappa})$ for
an absolute $\kappa>0$ independent of sufficiently small $\epsilon,\eta$.
Their neighborhoods have total measure $O(R^3/X)$ by the same
change to $\beta$. Choose $\epsilon$ small compared with $\kappa$.
The surviving interval is of radius $O(R/V)$. On any part outside
the desired cutoff use (5) and decay of $\widehat g$. This proves
(4). Also, at any nonintegral rational center $\theta_0$ of
denominator dividing $7Md$, with $d\le X^\eta$, or any such center with $l\ne0$,
the same freezing argument works throughout distance $3R/V$,
since the denominator of $13z$ is now at most $7Md$. Here and below
take $\eta$ sufficiently small compared with $\epsilon$.

## 5. Inverting the counts

For $N$ in the theorem put $n=(N-1)/2$. Choose the power of two $X$
so that $n/(.726Q^jX)$ lies in $[78,121]$ or $[110,158]$, taking
$u=31$ or $41$ respectively. The union covers a full factor of two.
By (3), $n/V$ lies in $[75,121]$ or $[106,158]$ respectively,
strictly inside the support in (5) with a uniform margin.

For five inputs use weights $w=(3,3,1,1,1)$ and residues of $H_i$
modulo seven equal to
$$
        N+1,\quad N+2,\quad N+4+1,\quad N+4+2,\quad N+4+4.
$$
For three inputs take $w=(1,1,1)$ and residues $N+1,N+2,N+4$.
Set $K=7Md$ with $d=1$ for the basic statement. Choose $Y_i\equiv a_i\bmod K$ by those residues and
$Y_i\equiv n\bmod Md$, and also impose $U_i\equiv0\bmod M$.
Then $\sum w_i a_i\equiv n\sum w_i\bmod K$. Moreover
$Y_i=A U_i+(A-1)/2+B u_i'$ fixes a common $u_i'\bmod M$ since
$3\nmid B$. In particular division by three twice leaves integral
averages for both $U$ and $u'$ since $9\mid M$. This also proves the
integrality and parity claims for $C$ and the averaged $h'$.
Reducing the last three heights of (1) modulo seven gives $C=N+4$
there, as required.

Write $s=5$ or $3$, $W=\sum w_i$, and
$$
 f_a(\theta)=\frac1{KM}\sum_{v\bmod K,\,l\bmod M}
                 e(-av/K)\Phi_l(\theta+v/K).
$$
This is the characteristic sum restricted by the two congruences,
normalized by the original input count. The coefficient at $Wn$
of $\prod_i f_{a_i}(w_i\theta)$ is the desired probability before
discarding inputs with too few replaceable windows.

On the disjoint arcs $\theta=k/K+\tau/V$, $|\tau|\le R$,
each factor equals
$$
 \frac{e(k w_i a_i/K)}{KM}\widehat g(w_i\tau)
           +O(X^{-\kappa}+R X^{-1/2})
$$
by §4, shrinking $\kappa$ if necessary. The phases cancel against
the target character. Integrating gives the main term
$$
       \frac{K}{(KM)^s V}\, g_w(Wn/V),                          \tag{7}
$$
where $g_w$ is the convolution of the densities of independent
variables with densities $g$ scaled by the respective $w_i$.
It is bounded below by a positive constant, by integrating in a
small box about the common interior point and solving for the last
coordinate. Extending the integral to the real line costs a relative
$O(R^{1-s})$ by Fourier decay. The errors integrated over these
arcs cost $O(K R(X^{-\kappa}+RX^{-1/2})/V)$.

Off the arcs a factor with weight one has every translated term
in the suppressed set in (4). By convexity the same moment bounds
apply to the averages, and integer dilation preserves the full
integrals for the other factors. For five inputs use Hölder with
five fifth moments. This gives $O(X^{-1-\xi'})$ for the omitted
integral for an absolute $\xi'>0$, using the fourth moment and
$|f|\le1$ on the other four. For three use Parseval and Hölder
with the sixth moments. The sum of squared errors of the omitted
Fourier coefficients is $O(X^{-1-\xi'})$. Discarding the exceptional
inputs of §3 in any factor costs $O(X^{-\delta_0})$ in supremum norm.
For five inputs multiply this by four fourth-moment norms. For
three square the error and integrate the two remaining squared
factors using fourth moments. Restrictions to good inputs cannot
increase any fourth moment here, since by orthogonality it counts
a subset of the original equal-sum quadruples with the same
normalization. Telescoping, the same two error
bounds persist after decreasing $\xi'$. This argument applies to
the whole circle for the discarded inputs.

Choose $\eta$ small enough that all pointwise errors are smaller
than half the lower bound in (7), for large $X$. Multiplying by
$X^s$ gives the claimed five-input count. For three, group targets
by $n\bmod K$ to keep the function in Parseval fixed. The number
of exceptional targets for a fixed width, seed and word is at most
$$
            O\big(K (K^2 M^3 V)^2 X^{-1-\xi'}\big).
$$
There are boundedly many widths per $j$ in a dyadic target interval.
Choose $c$ sufficiently small that $A,M,d\le X^\eta$, $X\ge T^{1/2}$
and all factors $A^2K^5 M^6$ and the counts of words and choices of $d$ combined cost
at most $X^{\xi'/2}$ uniformly. This is possible since their product
is bounded by $T^{O(c)}$, including the sum over lengths.
This proves the asserted exceptional bound, reducing $c$ also for
the physical depth in §3.

## 6. Why a single input cannot do this

Here is a deliberately loose explicit sieve to distinguish (1) from
individual hits. It uses the large cost $Q^3$ of the first three
blocks. For odd $1<d\le X^{10^{-11}}$ and reduced $a/d$ we have
$$
                   |\Phi_0(a/d)|\ll X^{-10^{-10}}.              \tag{8}
$$
We include constants to make the density conclusion independent of
unspecified savings. For the linear cases in §4 use all bits. Either
a geometric progression costs at most $d/X$ or one bit per pair
costs at most $\exp(-2/39^2)$.

Otherwise let $q=d/(d,13A)>1$ be the odd conductor on $P/2$.
For $q=3$ the nonadjacent kernel, continued to distance one, is
a multiple of $x^2$ plus unary terms modulo three. Expand its
phase in three characters of $x\bmod3$. The remaining adjacency
term is nonzero mod three. Conditioning every third bit leaves
pairs with normalized matrix norm $\sqrt{3}/2$ apiece (squared
singular values $3/4,1/4$). This suffices.

For other $q$ use the odd case of the
[mixed digit estimate](chan-pak-binary-contact-windows.md#a-uniform-estimate-including-mixed-moduli).
To make the loss explicit put $q_0=q/(q,3)\ge3$ and
$r_0=\lceil\log_2 q_0\rceil$. Alternating groups of $r_0,r_0+1$
bits with a one-bit spacer give, after omitting the last pair,
at least $m/(8r_0)$ factors for the **squared** mean for large $m$.
Indeed Cauchy–Schwarz duplicates the first groups. In each second
group the remaining bit phases $C_i$ have differences $2C_i-C_{i+1}$
which cancel all lower sites. Read from the top down these are
successive doublings of $t/q_0$, with each atom of $t$ of conditional
mass at most $2/q_0$ from the next first group, after fixing its
copy and all higher groups. This is precisely the mixed coefficient
$2^{d'-2}$ at distance $d'\ge2$ followed by the factor three from
the difference. Since $\sum\|2C_i-C_{i+1}\|^2\le10\sum\|C_i\|^2$,
the cosine product is bounded by
$\exp(-\sum_{i<r_0,\,i\ge0}\|2^i t/q_0\|^2/5)$.
Integrate from the lowest groups up.

For $r_0<1000$ the mass off zero is at least $1/3$, and for each
nonzero numerator some displayed distance is at least $1/4$.
For $r_0\ge1000$ count changes in the first $r_0$ fractional bits,
which distinguish all these fractions. Each change costs at least
$1/16$ in the sum of squares, giving the bound
$4(1+\exp(-1/80))^{r_0-1}/q_0$ on the conditional mean.
Both bounds are at most $\exp(-10^{-6}r_0)$, proving (8).

Take $z=X^{10^{-13}}$. By (8) the probability of $f\mid H$ is
$1/f+O(X^{-10^{-10}})$ for every odd squarefree $f\le z^2$.
Use the square weight on squarefree $d\le z$ coprime to 14.
For completeness put $G_z=\sum_d1/\varphi(d)$ on this support and
choose weights by
$$
 \sum_{d:\,l\mid d}\lambda_d/d =\mu(l)/(\varphi(l)G_z)
$$
on the same support, with $\mu$ the Möbius function.
Inversion gives $\lambda_1=1$, $|\lambda_d|\le d$.
The mean of $(\sum_{d\mid H}\lambda_d)^2$ is
$1/G_z+O(z^4 X^{-10^{-10}})$ by expanding
$(d,e)=\sum_{l\mid d,e}\varphi(l)$ in the main term.
Here $G_z\ge .1\log z$ eventually. Indeed even the sum of $1/d$
over integers coprime to 14 is $(3/7)\log z+O(1)$, and deleting
multiples of odd squares of integers at least three costs at most
$(1+\log z)\sum_{i\ge1}(2i+1)^{-2}\le(1+\log z)/4$ by telescoping.
Thus $H=p$ or $7p$ with $p>z$ costs at most
$2\cdot10^{14} X/\log X$ inputs altogether, since the weight is
one on each such input.

For $p\le T$ we have $X\le7T/A$ by (2)–(3). There are at most
$30^j$ words at depth $j$. The total for $Q^j>(\log T)^4$ is
$O(T/(\log T)^2)$ by summing the geometric series with ratio
$30/\sqrt Q$ and bounding the number of binary inputs across widths
by $14T/A$. For the remaining words the widths with $X<\sqrt T$
cost $O(\sqrt T\,(\log T)^4)$, and primes below any sieve cutoff
cost $o(T/\log T)$ as distinct primes. On all larger widths use
$\log X\ge(\log T)/2$. Summing over both seeds and dividing by
the prime count gives upper relative density at most
$$
  2\cdot4\cdot10^{14}\frac{14}{.726}
      \frac{(30/Q)^3}{1-30/Q}<10^{-27}.
$$
The same limitation applies a fortiori to a prime produced as the
base of a paired hit. For the older four fixed starts even allowing
arbitrary words from the sixteen letters gives only $O(\sqrt T)$
presentations up to height $7T$. Indeed $H_{\rm out}\ge D_{\rm out}/3$
and the sum of inverse square roots of the letter scales is below
$.277$ by the [all-word calculation](torus-all-word-prime-deficit.md#2-cost-of-all-the-words).

## 7. What a physical stopping argument still needs

For fixed $b$ one can test the larger positive register problem exactly.
All positive pairs with $u'\ge h'$ satisfying (3) at $H=N$ are given by
$$
 h'\equiv A^{-1}N\pmod{2B},\qquad
 1\le h'\le N/(A+2B),\qquad u'=(N-Ah')/(2B).
$$
The inverse exists since $A$ is odd and $3A-2B=1$. Thus there are
$N/(2B(A+2B))+O(1)$ candidates. The averages constructed here
produce such a pair inside the convex hull of actual paired inputs,
with both coordinates integral. A sufficient construction would
realize one final pair and its sevenfold multiple by rooted boards,
possibly outside (2). Then MK and the same return finish the two
targets. Even an existence proof only for a single choice of word
per prime would suffice for the large primes. A finite initial range
would still have to be checked and the excluded primes handled as in
[the prime reduction](torus-return-digits.md). There is no claim
that a witness must arise by this route.

The [polynomial tests](torus-carry-realization.md) concern a different
possible realization operation. The [inverse carry census](torus-56-moore.md)
finds a genuine gap already at 41, and the
[shift and norm calculation](torus-shift-tree.md) gives unbounded
sequences of failed polynomial steps. None excludes a different
tournament at the desired scalar. This distinction is also important
in comparisons with prime gaps between squares, iteration of the
odd Collatz map, Fermat primality, or Pollock's additive problem.
The shared need to hit a particular integer after projection gives
no reduction among their witness predicates.

Run `python3 -B 04-computation/experiments/torus_fano_stopping.py`.
The [replay](../04-computation/experiments/torus_fano_stopping.py)
checks the [finite data](../04-computation/experiments/torus_fano_stopping.txt)
and examples. The asymptotic arguments above use inequalities,
independently of numerical distribution experiments.
