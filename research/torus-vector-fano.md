# Prescribing both registers of a Fano average

**PROVED with FINITE-EXACT inputs.** A physical pair $(h,v)$ records
the number of Hamilton paths of a rooted tournament and the count
when every entrance into its root is allowed. Call it paired if
$(7h,7v)$ is physical as well, and primitive if $\gcd(h,v)=1$.
The [previous averaging theorem](torus-fano-stopping.md) fixed a
linear combination. Here we fix both coordinates. The object we
retain from each binary word is its entire reversed integer.

For $X=2^m$ consider the box with a single lattice condition
$$
 54X\le v\le57X,\quad .47\le h/v\le .55,\qquad
 h\text{ odd},\quad v\equiv62X\pmod {13}.                       \tag{1}
$$
The original inputs below are 29-seed binary preparations at width
$m$, before MK, with their physical sevenfold copies. At a Fano mean
the three offsets are $1,2,4\bmod7$ in the first coordinate and zero
in the second. This survives as a Fano average after any short ABBJJ
return since its coefficient $b$ vanishes modulo seven.

* Every point of (1) for sufficiently large $m$ is a double Fano
  average of original inputs with weights $(3,1,1,1,1,1,1)/9$,
  in $\gg X^5$ ordered ways.
* Over $X^{1.258}$ distinct primitive points of (1) have actual
  paired realizations. For some $\delta>0$, over $X^{1+\delta}$
  primitive points have paired realizations **and** $\gg X^3$
  original five-input presentations with weights $(3,3,1,1,1)/9$.
  These assertions concern the final vector, allowing arithmetic
  intermediate means. The new centers also have direct physical
  three-input presentations on the new alphabet.
* For each large prime $p$ there are at least $p^{.629}$ distinct
  physical paired left inputs to the one-edge join with different
  primitive integral right partners giving the exact equations for
  $p$ and $7p$. Every right partner has the seven-input presentation.
  On the left one can prescribe an entire compatible ternary address
  of any fixed length $j\ge5$ and a reading modulo 1597 before a
  final moving-root edit.

**OPEN.** A single ordinary right tournament among the partners
would suffice for the two heights. There is no proved intersection
between the partner set and the physical set in (1). See the
[single-mean surgery](torus-paired-surgery.md) and its
[precision refinement](torus-paired-precision.md) for explicit hits.
The [all-word deficit](torus-all-word-prime-deficit.md) cautions
against counting modular hits in place of bounded-height coverage.

## 1. The reversed coordinate and the real interval

Use the [binary registers](torus-fano-stopping.md#2-exact-input-and-the-swap)
$h_x=29+62x-13P(x)$ and $v_x=62X-13R_m(x)$ for $0\le x<X$.
Here $R_m$ reverses $m$ bits, and
$P(x)=\sum_{a<i}x_a x_i(2^{i-a-1}+[i=a+1])$ is even. Write
$$
 U=(h_x-1)/2,\quad R=R_m(x),\quad n=(h-1)/2,\quad r=(62X-v)/13 .
$$
Use the indicated weights $w$ without the divisor 9. We seek
$\sum w_i(U_i,R_i)=9(n,r)$. Set $K=189$ and impose
$R_i\equiv r\bmod K$ and $U_i\equiv n\bmod27$. Choose the remaining
residues of $h_i=1+2U_i$ modulo seven as follows.

* For five inputs use offsets $1,2,4+1,4+2,4+4$ from $h$.
* For seven use $1$, followed by $2+(1,2,4)$ and $4+(1,2,4)$.

This prescribes $U_i\equiv a_i\bmod K$ with
$\sum w_i a_i\equiv9n\bmod K$. Grouping the indicated triples gives
integral intermediate means with the required residues. All inputs
agree with the output modulo 54 in height after each common return.

Put $t=x/X$, $s=R/X$, so $U/X=t(31-13s/2)+O(m/X)$ by
expanding the product. Fixing the low bits of $\sum w_i R_i$
constrains the high bits of the $t_i$. We first obtain a positive
smoothed count on that exact slice.

Let $l=5$ or $7$ and $S=X^\epsilon$ for small fixed $\epsilon>0$.
Drop the $U_i$ congruences temporarily. With the exact $R$ sum
and the $R_i$ congruences there are
$$
        \gg X^{l-1}/S\quad\text{tuples with}\quad
        \left|\sum w_i U_i-9n\right|\le X/(4S).                 \tag{2}
$$
Indeed put $s_0=r/X\in[5/13,8/13]$. At this common $s_0$ the
desired sum of $t_i$ is $T=9(h-1)/v\in[4.2,5]$ for large $X$.
Write $d_i$ for bit $i$ of $9r$ and $\rho=\sum d_i2^{-i-1}$.
Set the weighted number of ones at each site of the $R$ words to
$y_i=d_i+2c_{i+1}-c_i$, with $c_0=0$. This realizes the low bits
of the sum. The infinite sum of the reversed fractions then reads
$$
                   \rho+\tfrac32\sum_{i\ge1}c_i2^{-i}.
$$
Choosing $c_1\in\{2,3\}$ and $c_i\in\{2,3,4\}$ for $i\ge2$ fills
$[3,5.25]+\rho$ by binary expansion, covering $T$ for every $\rho$.
The first $y_0$ is between 4 and 7, the second between 1 and 7,
all others between 0 and 7. Both weight lists realize all totals.
The second row of bits has at least two possible assignments, so
choose one different from the complement of the first. As the
first row is mixed this forces a spread of at least $1/4$ among
the $t_i$ by their first two bits.

Fix just a large constant number of these rows to approximate $T$
within $10^{-5}$. Extend the low bits arbitrarily through
$k=\lceil 2\log_2 S\rceil$ on all but the last word, whose weight
is one. The exact sum determines the last residue modulo $2^k$.
Imposing the residues modulo $K$ independently is possible since
$K$ is odd. There are $\gg 2^{k(l-1)}$ choices.
Replace $t_i$ by the resulting $k$-bit approximations. On the
hyperplane $\sum w_i s_i=9s_0$ the desired real sum is affine
in the first $l-1$ coordinates with some derivative of magnitude
at least $13/16$, by the spread relative to the last word.
At the center its error is at most $.001$ for large $X$.
Let all other free coordinates vary within $10^{-5}$ of the center
and solve in this one coordinate to tolerance $1/(8S)$. All
coordinates including the last stay inside $(0,1)$, since the
adjustment is less than $.01$ and all weights are at most three.
The mesh $K2^k/X=o(1/S)$ therefore gives
$\gg (X/2^k)^{l-1}/S$ choices per prefix. The truncation and
product errors are $O(2^{-k}+m/X)=o(1/S)$. This proves (2).

## 2. Integer inversion on the exact reversed sum

Let $e(z)=\exp(2\pi i z)$. With $x$ uniform, put
$$
 F(a,b)=\mathbb E\,1_{R\equiv r\bmod K}\, e(aU+bR),
 \qquad W(a)=\sup_b |F(a,b)|.
$$
Integration is on the unit circle. Orthogonality in $b$ gives
$\int|F(a,b)|^2\,db\le1/X$ since $R$ is a permutation. We use
three consequences of the
[spacer and mixed digit estimates](torus-fano-stopping.md#4-distribution-at-integer-resolution).
For $J=2^{\lfloor(m-1)/2\rfloor}$ choose a reduced approximation
$13a=d/q+\lambda/J^2\bmod1$ with $q\le J$ and $|\lambda|\le J/q$.
Then
$$
 W(a)^2\ll\frac{\log X}J+
   \frac{\log(2+|\lambda|)}{q(1+|\lambda|)},\qquad
 \int W^4\ll X^{-1}\log^4 X.                                  \tag{3}
$$
Also near any nonzero rational center $a_0$ of denominator at most
$X^{2\epsilon}$, with $|a-a_0|\le1000 S/X$, one has
$W(a)\ll X^{-\kappa}$ with fixed $\kappa>0$ when $\epsilon$
is sufficiently small. Expand the residue condition in characters
of $R$. The mixed term of $P/2$ across one spacer is the reversed
lower integer times the upper integer. All $b$ terms are unary,
so the cited estimate applies uniformly. Freeze the outer quarters
for the detuning. If $13a_0$ is nonintegral apply the
[mixed digit estimate (4)](chan-pak-binary-contact-windows.md#a-uniform-estimate-including-mixed-moduli)
to $-P/2$. Otherwise the linear phases on two consecutive bits
satisfy $2t_{i+1}-t_i=93a_0 2^i\bmod1$ regardless of $b$, giving
a cosine loss in every pair. In particular
$$
              \int_{\|a\|>S/X}W(a)^5\,da\ll X^{-1-\xi}          \tag{4}
$$
for some $\xi>0$. For $q>S$ or $|\lambda|>S$, sum the second
term of (3) to power $5/2$ over $O(q)$ centers with measure
$d\lambda/J^2$, and integrate the first term once. The remaining
centers have total measure $O(S^3/X)$ and the nonzero ones admit
the stated saving. Around zero use (3) with $q=1$.

The normalized count is the coefficient at $(9n,9r)$ of the product
of factors
$$
         K^{-1}\sum_{z\bmod K} e(-za_i/K)
                         F(w_i a+z/K,w_i b).
$$
Use arcs $|a-k/(3K)|\le S/X$ for all $k$ modulo $3K$. An expanded
term there has a nonzero rational center in some factor unless
$a$ is centered at $t/K$ and $z_i=-w_i t\bmod K$ for every $i$,
since one weight is one. A nonzero center costs $O(X^{-\kappa})$.
Using two other factors in Cauchy–Schwarz in $b$, these terms
contribute $O(SX^{-2-\kappa})$. In the surviving terms the phases
cancel because $\sum w_i a_i\equiv9n\bmod K$.

In those terms replace the sharp cutoff about $t/K$ by the tent
$(1-X|a-t/K|/S)_+$. This costs $o(X^{-2})$. Indeed after the
$1/X$ from two factors in $b$, at $\tau=X(a-t/K)$ use (3) on
at least three remaining factors, with $q=1$. The integral on
$|\tau|\le S$ of
$$
 \frac{|\tau|}{S}\left(\frac{\log X}{J}+
              \frac{\log(2+|\tau|)}{1+|\tau|}\right)^{3/2}
$$
tends to zero. The tent has Fourier coefficients
$(S/X)\operatorname{sinc}^2(\pi k S/X)$ with
$\operatorname{sinc}(t)=\sin(t)/t$, value one at zero.
Thus the main contribution is at least a fixed multiple of $X^{-2}$
by (2) and positivity, including the constant $K^{1-l}$.

For seven inputs, off these arcs use Cauchy–Schwarz in $b$ on
two factors and (4) with Hölder on the other five. Every
$w_i a+z_i/K$ stays away from zero by at least $S/X$.
This gives $O(X^{-2-\xi})$, proving the first assertion.

## 3. Five inputs on a thin set of physical targets

Here is a sufficient test on a set $E$ of distinct targets $(n,r)$
from (1). Let $\epsilon$ be as above, choose $0<\eta<\epsilon/2$,
and take any fixed $\delta_1>0$. Suppose
$$
 |E|\ge X^{1+\delta_1},\qquad
          \max_r\#\{n:(n,r)\in E\}\le |E| X^{-1+\eta}.           \tag{5}
$$
Then all but $o(|E|)$ targets in $E$ have $\gg X^3$ five-input
presentations. The second hypothesis matters because one coordinate
is fixed exactly throughout the inversion.

Split into the fixed number of residue classes modulo $K$ in both
coordinates, retaining the original denominator $|E|$ throughout.
For any one class let $c_{nr}$ be coefficients of modulus at most
one supported in that class. Write
$$
 B(a)^2=\int\left|\frac1{|E|}\sum_{n,r}c_{nr}
                       e(-9na-9rb)\right|^2\,db .
$$
Then $\int B^2\le1/|E|$ and $\sup B^2\le X^{-1+\eta}$ by (5).
Choose coefficients to sum the absolute values of the off-arc
errors. Cauchy–Schwarz in $b$ against one of the five factors
leaves $X^{-1/2} B(a)$ times four functions $W$. By the arithmetic
mean inequality on fourth powers it suffices to prove
$$
           \int_{\rm off}W(wa+z/K)^4 B(a)\,da=o(X^{-3/2})        \tag{6}
$$
for $w=1,3$ and every $z$. The first term of (3) squared costs
$O(X^{-1}\log^2 X/\sqrt{|E|})$. For $q,|\lambda|\le S$ the
nonzero centers cost $O(S^3 X^{-1-4\kappa}\sup B)$, and zero
centers outside the cutoff, if any, use the convergent tail
in (3).

For the rest use dyadic ranges $q\asymp D$, $1+|\lambda|\asymp L$,
$DL\gg S$. For each fixed detuning include **all** numerators
modulo $q$, including nonunits, and all inverse branches of
$13(wa+z/K)$. This increases the sum of $B^2$. Averaging over the
resulting grid of $13wq$ points kills a term unless
$q\mid 9(n-n')$ and the two $r$ coordinates agree. Summing over
$q$ gives a bound on the sum of $B^2$ over the grids of
$$
    O\left(D^2/|E|+D X^{-1+\eta+o(1)}\right).
$$
Here diagonal terms use all denominators. Each nonzero difference
has $X^{o(1)}$ divisors, and (5) bounds the pairs with equal $r$.
Thus the sum of $B$ is at most a constant times
$D^2(|E|^{-1}+X^{-1+\eta+o(1)}/D)^{1/2}$ by Cauchy–Schwarz.
Multiplying by the detuning length $O(L/X)$ and the bound
$O(\log^2 X/(DL)^2)$ gives
$$
     \ll \frac{\log^2 X}{XL}
         \left(|E|^{-1}+X^{-1+\eta+o(1)}/D\right)^{1/2}.
$$
Since $DL\gg X^\epsilon$ this saves a power over $X^{-3/2}$,
even after summing the dyadic ranges. This proves (6). Consequently
the mean absolute off-arc error is $o(X^{-2})$. The uniform positive
main term in §2 gives the assertion.

## 4. Realizing the centers by paired tournaments

The starting tool is the
[156-letter primitive port construction](chan-pak-primitive-port-growth.md).
We change its readout by a marked attachment. For clarity use its
notation locally. A body is a tournament with a tagged subset.
Let $g$ be its path count and $f$ its number of ordered two-path
covers, either part allowed empty. In those covers let $P$ count
second paths starting in the tag, $Q_*$ first paths ending outside
the tag and $E_*$ first paths ending and second paths starting in
the tag. Let $S_*$ count Hamilton paths ending in the tag, and put
$H_*=g+P-S_*-E_*$. This equals the count on adjoining an apex
beating the tag, by splitting a path at that apex. Subscripts
distinguish the body readings from the return scale and Fourier
parameters. Across an ordinal sum $AB$, $f,g$ multiply and
$$
 P_{AB}=P_A f_B+g_A P_B,\qquad
 Q_{*,AB}=Q_{*,A}g_B+f_A Q_{*,B}.
$$
We use the defect estimate from the cited construction
$H_*=P Q_*/f+O(lg)$ on an ordinal word of $l$ letters from a
fixed alphabet. It follows by telescoping the displayed defect
formula there.

Take the 29-seed and its sevenfold partner and append a sink to
each, leaving the old root marked. Their four registers are
$(29,0,62,13)$ and seven times that vector. Append the **converse**
of the body so that only its tagged vertices beat the mark, and
all other contacts from the old board point forward. The resulting
paired registers are
$$
 \begin{aligned}
 h&=29g+62P-13E_*=16g+49P+13(H_*+S_*),\\
 v&=62f-13(f-g-Q_*)=49f+13(g+Q_*).
 \end{aligned}                                                \tag{7}
$$
Indeed the two readings follow from the
[marked block edits](torus-return-heights.md) with reversal
interchanging starts and ends. Thus both registers multiply by
seven on the partner board, without any height-seven component.
Also $h/v=P/f+O(lg/f)$ since $v\ge49f$. We must retain the
term in $E_*$ to vary $h$ without changing $v$.

**Alphabet.** Use the
[certified letters](chan-pak-primitive-port-growth.md#a-156-letter-code)
with $g$ supported on $5,19,23$ and $f$ on $2,17,37$.
Take a fixed family of $B_0$ blocks of the same composition with
common products $F_0,G_0$ such that
$\sigma=\log B_0/\log F_0>1.258$. Each starts with a singleton
with either tag independently available. These exist by the
multinomial argument there using $\sum f_i^{-1.258}>1$.
Use the following order.

1. Six singletons with tags $100000$, then three fully tagged
   guards of types $(g,f)=(65,976),(23,272),(23,296)$.
2. $k$ free blocks, followed by
   $r_0=\lceil k/\sqrt{\log(k+2)}\rceil$ copies of the two neutral
   alternatives $(g,f,P,Q_*,S_*)=(65,976,206,570,28)$, with
   $E_*=40$ or $42$ and the same complementary start count.
3. Fully tagged guards $(65,976),(19,256),(23,272)$, boundedly
   many more fully tagged $(23,272)$ letters, then a suffix of
   $s$ tagged singletons.

Changing $j_0$ of the neutral choices from 40 to 42 changes $h$ by
$-26 j_0 g/65$ with no other change to $P,Q_*,v$. This follows
from the ordinal join formulas since only the internal $E_*$
changes. Tag the suffix so that its $Q_*$ reading $q_*$ has
$.499\le q_*/2^s\le .501$ and $q_*\equiv0\bmod 5\cdot19\cdot23$.
Every number from zero to $2^s-1$ is available by reading the
complementary tag bits low first. Take $s\ge 30$. The resulting
$v/f$ lies in $[55.48,55.52]$ since
$(g+Q_*)/f\in[q_*/2^s,(q_*+1)/2^s]$. Also
$P/f\in[32/64,33/64]$ by the prefix.

**Calibration.** Require $|f/X-1|<.001$ and $f\equiv X\bmod13$.
The same argument can make the relative tolerance arbitrarily small,
and for a general real scale we can drop the congruence. The product
before extra guards and suffix is $F$ with $13\nmid F$. We seek
$f=F\cdot272^t 2^s$. Use even $t$ so $272^t\equiv1\bmod13$,
and prescribe $s$ modulo 12 since 2 has order 12 modulo 13.
The positive multiples of $2\log_2(272)$ are dense modulo 12 by
irrationality. A bounded initial segment therefore suffices to
approximate any requested phase to fixed accuracy. Choose $k$
maximal with $F$ below $X$ divided by a sufficiently large constant
to leave $s\ge30$. Ratios of successive $F$ are bounded since
$r_0$ has bounded increments. Then $s=O(1)$ and
$k\log F_0=\log X-o(\log X)$. Alternatively take
$k=\lfloor\theta\log X/\log F_0\rfloor$ for small fixed $\theta>0$,
leaving $2^s=X^{1-\theta+o(1)}$. In both cases (1) holds since
$v\equiv49f\equiv62X\bmod13$, and the slope error tends to zero.

**Primitivity and residue choices.** All $v$ avoid $5,13,19,23$.
At 13 this follows from $49f$. At the other three primes the last
guards kill $g$ and the earlier $Q_*$ contributions modulo those
primes, and the suffix adds a multiple of each. At $17,37,61$
the first guards kill the later $Q_*$ contributions and $49f$.
The survivor $13(g+Q_*)$ reduces to 13 times 63 times the
$g$ product after the initial six singletons, a unit. At 13 the
first 65 guard also gives
$$
             h/v\equiv P/f\equiv33/64\equiv6\pmod{13}.
$$

Impose the following fixed residues for later use.
$$
 \begin{array}{c|cc}
 \text{modulus}&h&v\\ \hline
 27&1&1\\
 7&3&3\\
 41,\ 109961&-3&1\\
 1597^2&1&1
 \end{array}                                                  \tag{8}
$$
For the last row one may instead impose $h\equiv v\equiv1$
at any fixed power of 1597. Let $C$ be the product of the
pairwise coprime moduli used. It is coprime to $2\cdot13fg$.
The [primitive port sieve](chan-pak-primitive-port-growth.md#positioning-the-pair-and-keeping-it-primitive)
applies uniformly for each suffix. Here are the details of the
adaptation. For each of $C$ and $C\ell$ with $\ell\le k$ an odd
prime avoiding $13fgC$, every nonconstant character of $v$ has
mean $O(\exp(-c k/\log(2k)))$ on free blocks. Flipping the first
tag of block $i$ changes $v$ by a fixed unit times
$F_0^{i-1}G_0^{k-i}$ in that modulus. At the reduced character
denominator $d>1$, successive centered numerators obey
$G_0 a_{i+1}\equiv F_0 a_i\bmod d$. A run with
$|a_i|<d/(F_0+G_0)$ obeys equality, so lasts $O(\log d)$ by
growth. The cosine factors from the fair tags thus give the stated
bound. By inversion the required $v$ classes have positive fixed
density, and conditional on them the expected sum of reciprocals
of prime divisors $\ell\le k$ of $v$ outside $2\cdot13fgC$
is at most $\sum_{n\ge3}n^{-2}+o(1)<1/2$. Larger prime divisors
cost $O(1/\log k)$ since $\log v=O(k)$.

On a positive proportion the sum is at most $3/4$. Choose $j_0$
in $[4,r_0-4]$ in the unique class modulo $C$ giving (8) for $h$.
Among these $\asymp r_0/C$ trials each remaining odd prime of $v$
eliminates at most its reciprocal fraction plus one trial. There
are $O(k/\log k)=o(r_0/C)$ distinct primes by the factorial bound.
All guarded primes have already been handled, and $h$ is odd.
This gives primitive pairs with the required margin. In particular
changing $j_0$ by the triple $(1,2,-3)$ or its negative gives a
physical Fano average of this pair. Indeed the step is nonzero
modulo seven and one of the two signs makes its multiplier a
quadratic residue. One can keep any fixed extra neutral margin
by the same proof.

**Distinctness.** The body products are fixed, so $v$ recovers
$Q_*$. In particular different suffix readings cannot collide
because $0\le Q_*$ before the suffix is strictly less than the
corresponding $f$. For a common suffix the
[first-difference decoder](chan-pak-primitive-port-growth.md#why-the-resulting-ports-are-different)
still applies. After removing the common prefix, equality of
$Q_*/g$ rules out separation of the next letters by their residues
modulo the gcd of their two $f$ values. Their intervals for $P/f$
are then strictly separated. In the full word the separation is
multiplied by $g/f$ of the common prefix. The error in (7) divided
by this prefix factor is at most $O(l(65/976)^{r_0})=o(1)$.
Thus even the neutral corrections cannot merge distinct free words.

For bounded suffix length the count $\gg B_0^k$ proves the 1.258
assertion. For the second calibration use all eligible suffixes,
choosing one successful neutral correction per retained free word
and suffix. This gives
$|E|\gg2^s B_0^k=X^{1+(\sigma-1)\theta+o(1)}$ distinct points
and no $v$ fiber larger than $B_0^k$. Choose $\theta<\eta/2$
in (5). Section 3 now proves the five-input assertion for any
sufficiently small positive $\delta<(\sigma-1)\theta$.
Only $O(X)$ points in (1) can come from the original binary
families themselves since $v$ bounds their width. Thus the
physical centers necessarily extend beyond those graphs.

## 5. Expose a new root after the swap

Let $Q=25366448111847648$ be the common scale of one block.
Use $j\ge5$ blocks and any prescribed normalized ternary address
extending 23 modulo 27. Write $q=Q^j$, $A=1+2b$, $B=1+3b$.
On the new primitive physical pairs the MK return gives
$$
 H=Ah+2Bv,\qquad D=2h+6v,\qquad (H,3H-qD,H,3H-qD).
$$
By (8), $H\equiv3+8b\bmod1597^2$. Hence any height residue
modulo 1597 is available by the
[five-block result](torus-fano-stopping.md#3a-a-finite-stopping-result-modulo-the-moore-label-prime),
and any modulo its square for $j\ge8$ by the
[eight-block result](torus-swap-lift.md). Fix the word *before*
calibrating the size. The two equal readings $(H,H)$ would force
a common factor in the join. Now append **M**, a vertex beating
only the mark and becoming the new mark. This gives the paired port
$$
                  (a,c)=(qD-H,2H).                             \tag{9}
$$
The change BA to AB at block $i$ thus acts by
$42DQ^i(-1,2)$ on this pair. The transformation (9) has determinant
$-4q$, so is injective. Its coordinates are positive with $a<c$,
since $.726q<A<.742q$ and $2B=3A-1$.

**Primitivity survives.** We have $\gcd(H,D)=1$ by the unit
determinant relation $3A-2B=1$, primitivity of $(h,v)$ and oddness
of $H$. Also
$Q=2^5\cdot3\cdot13\cdot41^2\cdot109961^2$.
At 3 the address makes $A=0\bmod3$ and (8) handles $v$.
At 41 and 109961 we arranged $D=0$ and $H=-v$ in the corresponding
field. At 13 the address forces $b=0,2,12\bmod13$ and
$H/v=8+18b$ is a unit by §4. Thus $\gcd(a,c)=1$ and $13\nmid a$.
Also $Q\equiv1\bmod7$ and $7\mid b$, giving $a\equiv1\bmod7$
by (8). This last residue preserves the Fano offsets of the right
input.

**Return to the prescribed answer.** For a large prime $p$ take
$Z$ a power of two in $[100\sqrt p,200\sqrt p)$. Give the right
input the box (1) at scale $Z$. For $t=h/v$ and a possible
right slope $y$ put
$$
 L(t,y)=y\big(2q(t+3)-(At+2B)\big)+4(At+2B).
$$
Thus $ay+2c=vL(t,y)$. Use the first calibration of §4 with
relative tolerance $.001$, without the congruence on $f$, at
the real scale
$$
 F_{\rm aim}=\frac{p}{55.5^2 Z L(.508,.51)}\asymp \sqrt p/q.
$$
For $.49\le y\le .53$ the real solutions
$$
             V=\frac p{ay+2c},\qquad b_R=yV
$$
satisfy $54Z<V<57Z$. For example $t\in[.499,.517]$ eventually.
Dividing $L$ by $q$ and using $2B=3A-1$ shows its ratio to
$L(.508,.51)$ lies between $.986$ and $1.014$ there. The other
uncertainty is $v/(55.5 F_{\rm aim})\in[.998,1.002]$.
The resulting $V$ interval has length at least $.5Z$, since
$|dV/dy|=V(a/c)/(2+y a/c)$ and $.84<a/c<.89$.

Impose $2cV\equiv p\bmod a$ and $V\equiv62Z\bmod13$.
Then $b_R=(p-2cV)/a$ is an odd integer. We can additionally
impose $b_R\equiv1\bmod27$, since $a,c$ are units modulo three.
Finally require $b_R+4V\equiv5\bmod7$. Since $a\equiv1,c\equiv4$
modulo seven, the equation gives $b_R+V\equiv p$ there, so this
determines $V\bmod7$ compatibly. The step is now $7\cdot351a$,
less than $.5Z$ since $a<c<p/(108Z)$. The right pair $(b_R,V)$
is primitive since its gcd divides $p$ and $V<p$. Different
left pairs cannot give the same right pair, since $a$ would be
determined modulo $2V$ and lies strictly between zero and $2V$,
and then $c$ is fixed. The count from §4 is
$F_{\rm aim}^{\sigma-o(1)}>p^{.629}$, even for
$j\le c_1\log p$ with sufficiently small absolute $c_1>0$.

For each match we now have
$$
                a b_R+2cV=p,\qquad 7a b_R+14cV=7p .
$$
Apply §§1–2 to the right pair. At all seven input positions the
[one-edge join](chan-pak-prime-port-matching.md#a-port-and-a-scale)
is an actual tournament in each lane. Their weighted means are the
two targets, the lower inputs agree with $p$ modulo 54, and their
two-level Fano pattern is retained because $a\equiv1\bmod7$.
A realization of the right pair itself would give both exact heights
directly, using the two physical left copies. All bounds here use fixed moduli
in (8). The construction
removes the need to realize the septuple of the right pair. It
does not yet realize an arbitrary selected right pair.

**Extra physical levels.** Every input of the seven-term
presentation can itself have growing physical Fano depth in the
joined counts. Keep the right input fixed at $(b_i,V_i)$. Vary
the neutral counter on the left. The first-register coefficient
in the output is
$$
                  (2q-A)b_i+4A V_i.
$$
It equals $b_i+4V_i\bmod7$ and is zero modulo three.
The weighted seven-term presentation can be chosen so all these
coefficients are nonzero modulo seven. To see the required detail,
the seven offsets of §1 have residues $1,3,4,6,5,6,1$. They
miss $2$, and we chose $b_R+4V\equiv5\bmod7$. Thus changing
$j_0$ by $9(1,2,-3)$, choosing a common sign independently for
each triple, gives the required residues and preserves the
height modulo 54 since the neutral step is even. In §4 restrict
$j_0$ to the middle half of its interval. The sieve still works
and allows $\lfloor r_0/120\rfloor$ recursive levels in either
direction. The same construction works with a fixed actual right
input whenever $b_R+4V$ is nonzero modulo seven.

## 6. Two complete physical trees

**FINITE-EXACT.** For the left body take seven neutral letters,
the first three using $E_*=42$ and the others $E_*=40$. Append
the body of outmasks $(16,1,3,7,14)$ tagged at vertex 1, then
an untagged singleton. The five-site letter has $g=9$, so a
unit neutral change now gives a first-register step divisible
by 18. Formula (7) gives
$$
       (h,v)=(1916650125085415966059769,8476059542209463434276439).
$$
Use the [four width-24 inputs](torus-paired-precision.md)
on the right and append the seven bits of 64 low first.
The right child is $(86750380071,172837657075)$. Apply MK, the
indicated word and M on the left, followed by the one-edge join
with this right child. The two resulting prime heights are

    AJBJB BJJBA BABJJ
    276590421916015638363543191375587899891122642599889596518720796160477572862638032982867
    AJBJB BJJBA ABBJJ
    276590421916016531961435171647067949732235306946815342651165739892680308191486599066451

Here $j=3$ and the address is 23 modulo 27. The gain is
$42D Q^2(4V-b_R)$ by (9). In both trees first take all three
right parents, then at each parent vary the number of neutral
letters of the second type from three by $(1,2,-3)$, with signs
$+,-,-$ respectively in the right table order. Both levels have
actual paired tournaments at every node and exact Fano averages
in the lower lane, with one common residue modulo 54 per tree.
The examples use the join formula directly, independently of the
asymptotic size conditions.

**Checks.** Run `python3 -B 04-computation/experiments/torus_vector_fano.py`.
The [replay](../04-computation/experiments/torus_vector_fano.py)
and [results](../04-computation/experiments/torus_vector_fano.txt)
check the finite identities independently of the asymptotic
argument. The entropy input uses the cited primitive port certificate.

The [four explicit tournaments](../04-computation/experiments/torus_vector_fano.json)
are stored as hexadecimal outmasks. Bit $j$ in row $i$ means
$i\to j$, with both indices starting at zero. The orders are 253
for each prime and 255 for its sevenfold partner. The replay
rebuilds these rows, verifies strong connectivity and compares
the data byte for byte. Heights are certified through the exact
composition laws, with subset path counts as controls on small
boards. The large boards are not enumerated path by path.
