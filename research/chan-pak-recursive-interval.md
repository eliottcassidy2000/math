# Entering the empty interval recursively at fixed gap

**PROVED with a finite alphabet.** The five choices at a site give
every next base-five digit of the height exactly once. The very same
comparison orders the five real intervals strictly. This lets us
enter the interval in the [two-placement bracket](chan-pak-same-gap-bracket.md)
to logarithmically many depths, and also proves an obstruction to
completing this particular recursion. All statements concern actual
Hamilton path counts of tournaments.

**A second result, independent of the sieve.** Sections 8–9 give a
determinant congruence for every finite ordinal alphabet. For singleton
and four words it leaves only $O(\log x)$ possible opposite readings
per product and length at an exact target when $5\nmid x$. At almost
every prescribed gap the minimum height steps at fixed readings are
attained, with a factor of five depending on whether fours can touch.

## The result

Fix $0<\epsilon<1/2$. Let $M,A,\beta,C,z$ be the fixed constants in
the [bracket](chan-pak-same-gap-bracket.md). For some positive
$\kappa,\lambda,\eta$, for every sufficiently large prime $p$ and
every integer $1\le q\le p^\lambda$ coprime to $M$, put
$m=\lfloor\kappa\log_2 p\rfloor$ and $F=1024$. There are **one**
$x\asymp p$ and one $u\asymp p^{1/2+\epsilon/2}$ with these properties.

* For all but $O(\log m)$ of the integers $0\le j<m$ there are, on
  **each** side of $p$, at least
  $$
     p^{0.05\epsilon}\,5^{m-j}\exp(-O(\log^2(2+m-j)))
  $$
  distinct integers $N$ satisfying
  $$
   N\equiv p\pmod{2Aq},\qquad v_5(N-p)=j,\qquad
   |N-p|\asymp A\,5^j F^{m-j}u < p^{1/2+\epsilon}
  $$
  where the upper bound on $|N-p|$ holds even with the implicit
  constants. In particular all the inner levels $j\ge\lfloor m/2\rfloor$
  share the additional growing modulus $5^{\lfloor m/2\rfloor}$.
* At the center, with $N\equiv p\bmod 2Aq5^m$, there are at least
  $p^{0.05\epsilon}$ choices on **each** side at distance
  $\asymp A5^m u$. The target inverse height is an odd integer.
* Every such $N$ has the [six simultaneous counts](chan-pak-adaptive-gap.md)
  at gaps $480x,1440x,480zx$. The last pair is $N,N+480zx$ and both
  its sevenfold multiples are realized too. All six base counts avoid
  prime factors through $p^\eta$. The strong hosts have $O(\log p)$
  vertices. The two contact weights and the two Nim sums are fixed
  across all levels and signs. Adjacent contacts are allowed.
* **Additional motion in the same residue.** Each of these $N$ can
  simultaneously be the center of an arithmetic progression of
  $\asymp\log p$ realized counts with the same gap, digital statistics
  and residue modulo $5^m$. For $q=o(\log p)$ an unbounded subprogression
  keeps the full congruence. For any fixed length one can even retain
  roughness throughout a subprogression. See §7 for the precise
  dependence on $q$ and the step.
* Even if all digital, congruence and sieve restrictions on the
  **choices** are dropped, the recursion below at this $x$ leaves
  $|N-p|>A5^m u$. This includes arbitrary strong-compatible prefixes
  of singletons and ordinary fours of **any length and product**
  before the prescribed $m$ letters and zero tail. In particular
  the integer quotient $(N-p)/(2Aq5^m)$ at the center has magnitude
  greater than $u/(2q)$.

The final assertion concerns the scaled lower terminal with the fixed
apex convention. It does not exclude other endings, other gap
multipliers or other constructions of $p,7p$. The general Chan–Pak
problem remains **OPEN**.

**Inheritance.** The gap is the third reading. The old placements
bracket an integer but miss it by a growing amount. A
[third placement and reverse obstruction](chan-pak-placement-hole.md)
show why varying a suffix at that same gap need not work. Here the
extra coordinate is the *other* reading $Q$ modulo five. For comparison,
the [actual steps 2, 10 and 50](chan-pak-generator-addresses.md)
and [legal reversals](chan-pak-legal-swap.md) move by small integers
at varying addresses. The latter cannot be repeated independently
on disjoint intervals. We instead keep the gap identically constant
at every site and compare ordinary sizes with the place values.

## 1. Five choices, one gap

Use the [profile and attachment formulas](chan-pak-adaptive-gap.md#1-opening-the-chain-without-changing-the-third-reading).
A word has profile $(g,f,P,Q,S,T,E)$, with $h=g+P-S-E$. In an
ordinal product $LD$ the two products $g,f$ multiply and
$$
 \begin{aligned}
 P_{LD}&=f_D P_L+g_L P_D,\qquad S_{LD}=g_L S_D,\\
 h_{LD}&=g_D h_L+g_L(P_D-S_D-E_D)+P_L Q_D+S_L T_D .
 \end{aligned}
$$
Use a nine-site word with one ordinary four. The four starts at the
specified zero-based site and the low bit of the mask marks site zero.
All five letters have $(g,f,P)=(5,F,432)$.

| start | mask | $Q$ | $S$ | $T$ | $E$ | weight |
|---:|---:|---:|---:|---:|---:|---:|
|0|25|971|0|3|18|3|
|1|30|965|0|5|22|4|
|2|58|929|0|5|36|4|
|3|30|893|0|5|52|4|
|5|214|557|2|5|190|5|

**FINITE-EXACT.** In the one-four alphabet with all contact masks,
nine is the first site count giving all five residues of $Q$ at one
$P$. The six such digits there are $300,432,462,557,587,719$.

Take a prefix $L$ with $(g,P,S)=(G,t,0)$, $25\mid G$, $5\nmid t$.
Append $m$ letters, then $b\ge1$ uncontacted singletons. The fixed
last ordinary site $\ell$ in the two-apex construction comes later.
Put
$$
 t_0=t,\quad t_i=F t_{i-1}+432\cdot5^{i-1}G,\quad
 x=2^b t_m,\quad g_{\rm end}=5^mG .
$$
The last zero forces $S_{\rm end}=0$. The height of the scaled lower
terminal with this exterior is $N=A h+\beta g_{\rm end}+Cx$.
Iteration gives
$$
\begin{aligned}
 h={}&x+5^m(h_L-t)+\sum_{i=1}^m5^{m-i}(Q_i-F+5)t_{i-1}\\
    &-5^{m-1}G\sum_{i=1}^m(E_i+S_i)+5^{m-1}G S_m
       +\sum_{i=2}^m 5^{m-i}5^{i-2}G S_{i-1}T_i .               \tag{1}
\end{aligned}
$$
Indeed, subtracting $t_i$ after each join gives the previous
$h-t_{i-1}$ with multiplier five and the correction $(Q_i-F+5)t_{i-1}$
besides the boundary terms. The zero tail adds $(2^b-1)t_m+5^{m-1}G S_m$ to the preceding
$h$. The last line is zero modulo $5^m$, including the interaction
between neighboring masks.

If two words agree in their last $j<m$ letters and differ at $i=m-j$,
then
$$
 v_5(h-h')=v_5(N-N')=j .
$$
This holds even for different prefixes with the given parameters.
Reduce (1) after division of the difference by $5^j$. The surviving
factor $(Q_i-Q_i')t_{i-1}$ is a unit, since $t_{i-1}\equiv F^{i-1}t$
and the five residues are distinct. Also $5\nmid A$. Thus for each
fixed prefix all $5^m$ residues occur once. In particular the values
$2,10,50$ of the first three even spacings $2\cdot5^j$ describe
divisibility here. They need not describe a distance actually attained.

## 2. The real order has no overlaps

Assume $mG=o(t)$, as will hold below. Then
$t_a=F^a(t+O(G))$ uniformly. For two words as above, normalize their
height difference by $5^j t_{i-1}$. The leading term is $Q_i-Q'_i$.
For $i=1$ the prefix error has absolute value at most $5+o(1)$,
since $1\le h_L\le t+G$. For $i>1$ the prefix and earlier letters
together cost at most
$$
   5(5/F)^{i-1}+414\sum_{d\ge1}(5/F)^d+o(1)<2.1 .
$$
The last line of (1) costs $O(mG/t)=o(1)$ in either case.
The minimum nonzero difference in $Q$ is six. Consequently the
ordering from the **rightmost** differing letter is strict, with
separation $\asymp 5^j t_{i-1}$ in height. This is also true if
one prefix height is a real number in $[1,t+G]$.

Call the letter of $Q=929$ the middle letter. If all letters are
middle, (1) reads $h=H+5^m h_L$, where
$$
 H=x-5^m t-90\sum_{i=1}^m5^{m-i}t_{i-1}-36m5^{m-1}G.                  \tag{2}
$$
We will put the target at $h_0=H+5^m y$ with $1\le y\le t+G$.
For a differing letter at $i$, the two choices $Q=965,893$ give
the two signs. Each has distance between $30$ and $42$ times
$5^j t_{i-1}$ from $h_0$ for large $p$.

## 3. Aim the middle sequence at an integer

Use an internal adaptive word $U$ with $P_U=u$ and
$g_U=G_0=5^{k+r}$. The prefix $L$ consists of $U$, either one of
the six-site letters of digit 108 and mask 15 from
[the bracket](chan-pak-same-gap-bracket.md#1-two-placements-with-the-very-same-contacts),
then three inactive singletons. Thus
$$
 \begin{aligned}
 t&=8(128u+108G_0),\qquad G=5G_0,\\
 h_L&=t+(Q_D-128)u+5h_U-E_DG_0,\qquad
 (Q_D,E_D)=(96,22)\ \text{or}\ (60,52).
 \end{aligned}                                                  \tag{3}
$$
Set
$$
 h_0=\frac{p-\beta5^mG-Cx}{A},\qquad
 y=\frac{h_0-H}{5^m},\qquad 49u\le t-y\le51u .                   \tag{4}
$$
The inequality is first imposed over the reals.

Use $W=p^{\epsilon/2}$ and the adaptive budgets with
$n=\lfloor\log_2 W\rfloor$ as in
[the translated interval argument](chan-pak-same-gap-bracket.md#2-aim-the-gap-before-constructing-the-word).
In particular $G_0=o(W)$. Choose $\kappa$ so small that
$10m\le(\epsilon/10)\log_2 p$ and take odd $b$ within one of
$(1/2-\epsilon/2)\log_2 p-10(m+1)$. Then $b\to\infty$ and the
slope of $x$ as a function of $u$ is
$D=2^b F^{m+1}\asymp p^{1/2-\epsilon/2}$.
Choose $k$ before determining the interval, as explained below.

To see the size of the interval, put
$J(u)=A(H+5^m t)+\beta5^mG+Cx$. By (2) and (3),
$$
 J(0)=O(DG),\qquad J'=(A+C)D+O(F^{m+1})\sim(A+C)D.
$$
The correction follows by summing a geometric series of ratio
$5/F$. The two endpoints of (4) are
$(p-J(0))/(J'-aA5^m)$ for $a=49,51$. Hence
$u\asymp p^{1/2+\epsilon/2}$ and their difference is
$\asymp 5^m p^\epsilon$. In particular this interval contains a
translated interval of length $\lfloor W\rfloor$. We have
$mG=o(t)$, $x\asymp p$ and $F^m u=o(p^{1/2+\epsilon})$.
The two prefix choices in (3) straddle $y$ with distances
$\asymp u$ since $1\le h_U\le u+G_0$. This proves the real
estimates for the central sequence and for the other levels by §2.

**Local choices.** Take the fixed moduli and order budget of
[the integral inverse](chan-pak-same-gap-bracket.md#3-make-the-inverse-integral-and-remove-the-local-obstructions).
Require
$$
 x\equiv (p-\beta5^mG)C^{-1}\pmod A,\qquad
 x\equiv0\pmod{18369\cdot13783}.
$$
For the other scaled terminal the test after multiplication by $C$
is $C'p-(C'-C)\beta5^{m+1+k+r}$, with $C'=C+480z$.
The added $m+1$ shifts the excluded classes of $k$ without changing
the budget. Thus the same 4096 consecutive choices suffice, before
choosing $u$. At each prime of $q$ the condition $h=h_0\bmod q$
leaves at most five forbidden $x$ classes from the other forms,
since their determinants are units there. Avoid these and lift to
prime powers. The slope $D$ is a unit at all those odd moduli.

In place of the former condition $x=1\bmod5$ use
$$
       A H+\beta5^mG+Cx\equiv p\pmod{5^m}.
$$
It is affine in $u$ with slope $(A+C)D\bmod5$, a unit since
$C\equiv-2A\bmod5$. The intercept vanishes modulo five. Thus
$u,t,x$ are units there, and the congruence has a unique solution
modulo $5^m$. This makes $h_0,y$ integers. Here $h_0$ is odd by parity of the lower count. Since all $t_a$
are even, (2) makes $H$ even and $y$ odd.
Finally impose $u\equiv2G_0\bmod16$ for the obstruction in §6.

The combined progression has modulus $O(5^m q)$.
For the translated exceptional exponent $\delta>0$, take
$\kappa,\lambda>0$ small enough that $5^m p^\lambda<W^{\delta/2}$
(decreasing $\delta$ below one if necessary). Thus the progression
contains more than the $O_\epsilon(W^{1-\delta})$ exceptions.
One good $u$ fixes the gap and every site position for all that follows.

### Where the old interval went

Taking either mask 30 for the **last** nine-site letter is exactly
taking one inactive singleton, one old mask-15 placement, and two
inactive singletons. In the old notation this gives
$t_{\rm old}=2t_{m-1}$, $G_{\rm old}=5^{m-1}G$ before that placement
and zero tail $b+2$. For our new target
$$
   \frac{x-h_0}{t_{\rm old}}
      =\frac{45F}{F-5}+o(1)\in(45,52).
$$
This follows from (2), since $m\to\infty$. Thus the old pair
really does leave the old empty interval $|N-p|<10At_{\rm old}$.
With a last middle letter, the choices at all the levels $j\ge1$
constructed here lie **inside** it by §2 and (3). The gap, prefix
product at the old cut, and target are unchanged.

## 4. Keeping almost all the choices with one Nim sum

Measure the digit positions in the first contact row one-based in
the full word. The second row is fixed. We compare each nine-site
letter to mask 58. The two masks 30 toggle bits 2 and 5, preserving
weight. At a site where the former bit is in absolute position $a$,
the change of Nim sum is XOR by $a\mathbin{\rm xor}(a+3)$.

Take a pivot $i=m-j>49$. To its right use middle letters. At the
pivot take one of the two signs with mask 30. Exclude the first
occurrence among sites $49,\ldots,m$ of each possible XOR change.
This loses only $O(\log m)$ pivots. Indeed $a=O_\epsilon(m)$ and
$a\mathbin{\rm xor}(a+3)$ is determined by the low two bits of $a$
and the number of trailing ones in $\lfloor a/4\rfloor$ if the
addition carries. At one earlier site in this range use mask 30 as
well, cancelling the pivot's XOR.

**Balanced free segments.** In the remaining one or two free
segments between sites 49 and $i-1$ we retain at least
$5^{i}\exp(-O(\log^2(2+i)))$ choices in total with exactly the
middle weight and Nim sum. Here and below the implicit constant
absorbs the bounded number of fixed sites. To prove this, partition
a length $d$ by its binary expansion into chunks of $2L$ letters,
$L$ a power of two, and at most one leftover middle letter.

In a chunk compare its two halves of $L$ letters. Corresponding
absolute bit positions differ by $9L$, so their low $\log_2 L$ bits
agree. In the first half split positions at multiples of $L$.
Freeze the letters straddling these cuts to middle, and freeze their
mates too. There are at most a constant number per half. On each
remaining piece require weight equal to the middle weight. This
kills the change in the high XOR bits since the positions there
have the same quotient on division by $L$ and the weight change
is zero. The same partition works in the second half.

On a piece of $s$ letters the number of balanced choices is the
middle coefficient of $(1+3X+X^2)^s$, at least $5^s/(2s+1)$.
Indeed the coefficients are symmetric and unimodal by convolution
with $(1,3,1)$, or by expanding $(X+(1+X)^2)^s$.
Thus each half has at least $5^L/(2L+1)^{O(1)}$ choices up to a
fixed factor, with identical low-bit XOR histograms. Pair equal
low XOR changes across the two halves. Cauchy–Schwarz costs at most
another factor $L$ against the square of the half count. Multiplying
over $O(\log(2+d))$ chunks proves the claim. No assumption of
independence of the absolute Nim bits enters this step.

**Modulo three.** The first 48 letters are held in reserve. Start
them at middle. In these positions six sites have $a=0\bmod8$,
since successive starts differ by nine. Change zero, two or four
of those six to the $Q=965$ letter. Each change has XOR three, so
all three options preserve the Nim sum. Each increases $h$ by
$36\cdot5^{m-i'}t_{i'-1}+14\cdot5^{m-1}G$ at its site $i'$.
The second term is independent of the site and nonzero modulo three.
These switches have the same $S,T$ as the middle, so interactions
with adjacent letters do not affect the change. The three options
can therefore match the all-middle height modulo three. This
adjustment is independent of $h_L$. The prefix pair (3) already
agrees modulo three and has identical masks. Distinct free choices
remain distinct modulo $5^m$ by §1.

## 5. Retaining the same congruence and the six counts

At five all six forms vanish precisely for $h=2x\bmod5$. For a
last middle letter $h=x\bmod5$. If the pivot is last, vanishing
would require $\pm36=F2^b\bmod5$ by (1), impossible since $b$ is
odd. The other two letters in the table need never be used last.

At three use the [two internal 108 switches](chan-pak-adaptive-gap.md#4-put-all-six-heights-through-the-same-sieve)
of $U$ after freezing one common class of wide choices modulo three.
Their increments stay nonzero after multiplication by $5^{m+1}$
in (1) and (3). The first unscaled pair is already a unit and the
remaining two pairs forbid at most two classes in total. The correction
in §4 makes the same internal adjustment serve all signed choices
and the middle. The wide choices have already been restricted to a
common weight and Nim class. The position of every later letter is
independent of this resolution.

For each fixed choice of the suffix, prefix placement and retained
wide resolution, the coefficient of $h_U$ in $h$ is $5^{m+1}$,
a unit away from five. The narrow 10 switches of $U$ can thus target
$h=h_0\bmod q$ using the same most frequent Nim class. Apply the
[conditional sieve of the bracket](chan-pak-same-gap-bracket.md#4-do-the-last-sieve-separately-on-the-two-sides)
to each choice. In detail the adaptive character estimate at $qd$
for squarefree sieve divisors away from $30q$ gives conditional
errors $O(qd W^{-c})$ after summing the exclusions. Affine change
by $5^{m+1}$ merely permutes the input classes. Each prime forbids
at most six of them. Take $\lambda$ and the sieve level exponent
small enough to retain a power saving in the error sum. The same
dimension-six sieve supplies a survivor through $p^\eta$ for each
choice. No union bound over suffixes is needed, since the character
estimate is uniform in the prescribed residues.

Different retained wide choices still give different $h_U$ for
arbitrary narrow resolutions by the adaptive injectivity estimate.
There are at least $W^{0.12}$ such choices before weakening the
exponent. For different suffixes §1 distinguishes the outputs even
when the prefix changes. Taking the product with the count in §4
proves the asserted multiplicity. The common parity and congruence
of $h,h_0$ give $2Aq\mid N-p$. The strength, three exact gaps and
the two sevenfold companions follow from the original attachment.
Only the ordinary prefix and its contacts were varied.

## 6. Why the remaining quotient cannot vanish here

First allow **any** prefix of singletons and ordinary fours before
the $m$ letters, retaining $b,m,x$ and strength. Let its product and
digit be $\widehat G,\widehat t$. From the recurrence for $t_m$,
$$
 F^m(\widehat t-t)
    =432(G-\widehat G)\sum_{a=0}^{m-1} F^{m-1-a}5^a .
$$
The sum is odd, so $\widehat G=G\bmod 2^{10m-4}$. Both products are
powers of five with exponents $O(\log p)$, since the first tile is
active and $f=O(x)$ as in the [reverse bound](chan-pak-placement-hole.md).
For nonzero $d$, $v_2(5^{|d|}-1)=2+v_2(d)$ by factoring successive
differences of squares starting at an odd exponent. Thus the
exponents must agree for large $p$. This forces $\widehat t=t$.
Also $v_2(t)=5$ by (3), forcing the last prefix tile inactive, as
every active digit has valuation at most four and the preceding
product is odd. So every such prefix has $S=0$.

If a letter differs from middle, §2 already gives
$|h-h_0|>5^m u$ since the smallest scale $5^{m-1}t$ exceeds
$5^m u$ by a factor over 200. If all letters are middle,
$$
                       N-p=A5^m(h_L-y).
$$
Apply the [same-product reverse exclusion](chan-pak-placement-hole.md#the-last-active-tile)
to $L$, with its parameters $b=3$, $t_{\rm there}=u$,
$x_{\rm there}=t$ and $G_{\rm there}=G$.
Its digit hypothesis is exactly $u/G_0=2\bmod16$.
In that proof the only size errors are $O(G_0/u)$ and
$O((\log u)G/u)$, both tending to zero here. Hence
$(t-h_L)/u\le47.5+o(1)$ or $(t-h_L)/u\ge63-o(1)$.
By (4), $|h_L-y|>u$ in both cases. This proves the obstruction,
including on the unique suffix attaining the target residue.

**What would have to change.** Merely adding further copies gives
the same rightmost comparison whenever $mG=o(t)$ and the prefix
has these parameters. A different real interval at the *same*
residue would require an additional choice invisible to the
residue decoder, or a change in the aimed gap or terminal. The
proof gives no implication from density of other addresses to an
exact hit at a prescribed $p$.

## 7. An independent arithmetic progression at each level

There is a second way of varying the height. Hold **both** $P,Q$
and the boundary coordinates fixed, then change $E$ alone. This
moves inside the residue selected by the decoder. It also explains
why a full set of next digits says so little about the final quotient.

### An exact switch with zero guards

Use the same ordinary four. The following two eight-site words
have profiles as printed.

| start | mask | $(g,f,P,Q,S,T,E)$ |
|---:|---:|---|
|0|180|$(5,512,209,149,5,3,140)$|
|3|198|$(5,512,209,149,5,5,142)$|

Put one inactive singleton before the word and seven after it.
The resulting sixteen-site blocks have profiles
$$
       (5,131072,26752,130351,0,5,140\ \text{or}\ 142).
$$
The initial zero removes the difference in $T$. Since the only
varying coordinate is $E$, in **any** fixed ordinal context of
total product $g_{\rm end}$, changing 142 to 140 gives
$$
                      \Delta h=2g_{\rm end}/5 .                 \tag{5}
$$
This follows from the $h$ product rule in §1 on both sides.
There is no cross term. In particular in a word of $R$ such
blocks alone one obtains all $R+1$ consecutive steps indexed by
$0,\ldots,R$ of size $2\cdot5^{R-1}$. The first three step sizes
are **2, 10 and 50**. When a strong host is required, prepend a
contacted singleton. This keeps the step and the common gap within
each family. At a terminal the step in the lower Hamilton count is
multiplied by its $A_i$.

The contact statistic depends on the local labeling. In these
blocks fix the following convention *before* making either choice.
Let $d$ count the sites before the eight-site core, including its
initial guard. Map the four's local indices $0,1,2,3$ to the indicated
positions, carrying its arcs and contacts along. The last two columns
give occupied positions relative to $d$.

| parity of $d$ | image tuple | first core | second core |
|---|---|---|---|
| even | $(0,1,3,2)$ | $4,5,6,8$ | $2,3,6,8$ |
| odd | $(2,3,1,0)$ | $2,5,6,8$ | $2,3,4,8$ |

The changed pair always consists of consecutive absolute positions
starting at an even integer, hence has XOR one on both sides.
This uses one common labeling for both resolutions at a given
offset. It does not assert invariance under arbitrary relabeling.
All other letters keep their original conventions.

### Putting the switch inside the prescribed construction

Let $R$ be even with $R\asymp_\epsilon\log p$ and
$17R+4<(\epsilon/4)\log_2 p$. For the internal word $U$ of §3
use an adaptive word $V$ followed by $R$ guarded blocks and a
four-bit chain $0010$. Start with half the blocks of each type.
Write $v=P_V$, $g_V=5^{k+r}$, and let $P_B$ be the common digit
of this entire appended part $B$ including the four-bit chain.
Then
$$
     G_0=5^R g_V,\qquad u=2^{17R+4}v+g_V P_B,\qquad
                     u\equiv 2G_0\pmod{16}.
$$
This gives the required low bits automatically. The order budget
uses the extra known shift $R$. Still $G_0=o(W)$, since
$g_V\le W^{0.15}$ eventually by the adaptive quotas and
$5^R<W^{0.07}$. All odd prescriptions in §3 transfer to $v$,
with the same modulus bound. The real interval for $v$ has length
$\asymp 5^m p^\epsilon/2^{17R+4}\gg W$. Its location satisfies
$v\asymp p^{1/2+\epsilon/2}/2^{17R+4}$, since
$0\le P_B<2^{17R+4}$ and $g_V$ is negligible there. Thus the
translated argument applies to $V$ with the same budget $W$ and
a longer high chain than the budget requires.

At fixed $v$, $S_V$ is fixed by its compulsory last bit, so the
dependence of $h_U$ on $h_V$ has coefficient $5^R$ and constant
offset for the initial resolution. Steps in (5) then add exactly.
Consequently all of §§3–6 apply, with coefficient $5^{m+1+R}$ on
$h_V$ in the sieve. Selection of the common Nim class uses only
the fixed positions, and every resolution of the guarded blocks
has the same digital data. Write $K=m+1+R+k+r$. For each retained
central value $N$ of this progression we have realized every
$$
            N+2A5^{K-1}d,\qquad -R/2\le d\le R/2,\quad d\in\mathbb Z .
$$
At the other five forms use their own $A_i$ instead of $A$.
The transfers persist exactly. These changes leave the signs and
distance estimates intact by (3) and §2. All preserve the residue
modulo $2A5^m$. The full congruence modulo $2Aq$ holds exactly at
the indices divisible by $q$. Thus for a general power-sized $q$
the original guarantee is only for the center of this progression.

### A simultaneous sieve on a fixed number of its terms

For any fixed $s\ge1$ put $L_s=6(2s+1)$ and let $B_s$ be the
product of primes at most $L_s$. Assume $s q B_s\le R/2$, which
holds eventually for every $q=o(\log p)$ in scope. Take indices
$d=j' q B_s$ for $|j'|\le s$. Then all $2s+1$ terms can be
required to have the full congruence and all their six base
counts rough through $p^{\eta_s}$, with $\eta_s>0$ depending on
$\epsilon,s$. The multiplicity lower bounds for the centers
persist.

Indeed at primes through $L_s$ and at primes dividing $q$, all
offsets vanish. At primes dividing a leading coefficient $A_i$
the offsets of that form also vanish. Thus the constant-form
tests in §3 are unchanged. At other primes above $L_s$ there
are at most $L_s$ forbidden residues, fewer than the prime.
At smaller primes the original six-form exclusions suffice.
The same uniform character estimate in §5 applies to this fixed
collection, with sieve dimension at most $L_s$ and the level
and roughness exponents decreased if needed. In particular for
$q=1$ one gets actual common-gap progressions of any prescribed
fixed length on **both sides at every retained level**.

The exact progression also measures the shortfall. At the
middle sequence the total available travel in units of $A5^m$
is $2R G_0=o(u)$. The residual distance is greater than $u$
in those units. A further family of switches with this same
step and $O(\log p)$ total sites cannot bridge the interval.

## 8. An integer obstruction from the determinant

**PROVED.** For a nonempty word of $n$ tiles from any fixed finite
ordinal alphabet put
$$
    D=h-PQ/f,\qquad
    B=\operatorname{lcm}\big(\{g_i\}_i\cup\{g_i g_{i+1}\}_{i<n}\big).
$$
Here $g_i$ denotes the product reading of tile $i$ alone.
Then $B$ is bounded in terms of the alphabet, $B\mid g$, and
$$
                \boxed{\quad g/B\mid hf-PQ,\qquad |D|=O(ng).\quad}       \tag{6}
$$
Indeed the [normalized defect identity](chan-pak-primitive-port-growth.md#the-two-readings-of-an-ordinal-word)
is
$$
 \frac{D_{LR}}{g_Lg_R}
   =\frac{D_L}{g_L}+\frac{D_R}{g_R}-1
     +\frac{S_L T_R}{g_L g_R}-\frac{Q_L P_R}{f_L f_R}.
$$
Add one tile at a time on the right. Then $S_L/g_L$ is the
last tile's $S_i/g_i$. Multiply the resulting sum for $D/g$
by the full $f$. All the last fractions clear, while individual
tile defects and boundary terms have denominators dividing $B$.
The absolute estimate follows from bounded tile defects and the
two fractions lying in $[0,1]$. No coprimality of products is needed.

**Start from an exact answer.** At fixed $x=P$, $f,g,S$, the
terminal gives the required $h=(p-\beta(g+S)-Cx)/A$. Unless
this is an odd integer there is no candidate. Otherwise every
opposite reading satisfies
$$
    xQ\equiv hf\pmod{g/B},\qquad
    |Q-hf/x|=O(ng f/x).
$$
If the first tile is active then $x\asymp f$. Thus only
$O(n\gcd(x,g/B))$ integers $Q$ remain. One can use the common
lcm of all allowed single and adjacent products, replacing $g/B$
by $g/\gcd(g,B)$ when that lcm need not divide $g$.
In the singleton and four alphabet $g=5^K$, $n=O(\log x)$.
For $5\nmid x$ this is **only logarithmically many** candidates
for $Q$ per $K,f$. There are $O(\log x)$ choices of $K$ and
at most three of $f$ by $x<f\le32x/5$. The final $S$ is one of
boundedly many multiples of $g/5$ (use the last tile).
Thus even across all lengths this gives a list of $O(\log^2 x)$
candidate tuples $(K,f,S,Q)$ for an exact hit at such $x$.
It does not bound the number of words for a candidate or certify
that the required $E$ occurs.

The checker implements this inverse list as
`inverse_candidates(x, target, terminal)`, taking the slot triple
and yielding $(K,f,S,Q,h)$. With $n=\log_2 f-4K$ tiles, the 18
individual profiles satisfy $1\le D_i/g_i\le71/40$ by finite
calculation. Each join in the normalized identity contributes a
correction between $-2$ and zero. Thus it suffices to use
$$
        2-n\le (h-xQ/f)/g\le 71n/40 .
$$
The possible last tiles also require
$x\equiv (g/g_i)P_i\bmod f_i$ and $S=(g/g_i)S_i$.
The checker uses these tests and solves the resulting linear
congruence, including when $5\mid x$.

**Fix both readings instead.** At given $P,Q,f,g$, tournament parity
and (6) force the differences of $h$ to be divisible by
$$
 \begin{cases}
  2\cdot5^{K-1} & K\ge1,\ \text{no adjacent fours in either word},\\
  2\cdot5^{K-2} & K\ge2,\ \text{adjacent fours allowed}.
 \end{cases}                                                     \tag{7}
$$
Here $f$ is a power of two. In the second case the precise extra
digit is
$$
 \frac{hf-PQ}{5^{K-2}}\equiv
       f\sum_{i:\ g_i=g_{i+1}=5} S_i T_{i+1}\pmod5 .
$$
Only these adjacent terms in the normalized identity have a possible
denominator 25. Hence even allowing all contacts and rearrangements,
at fixed $P,Q,f,g$ the number of distinct heights is $O(n)$ by
(6) and (7). The linear bound and both spacings are sharp.

### Touching the fours recovers the missing factor

Use one zero, then eleven sites with two ordinary fours, then four
zeros. These are the *unguarded* eleven-site profiles.

| starts | mask | $(g,f,P,Q,S,T,E)$ |
|---|---:|---|
|0,7|913|$(25,8192,2025,3364,15,20,1160)$|
|0,4|1201|$(25,8192,2025,3364,25,20,1158)$|

With the guards the profiles become
$(25,262144,32400,252513,0,25,1160\ \text{or}\ 1158)$.
The gain in $h$ is precisely $2\cdot5^{K-2}$ anywhere in a word
having $K$ fours in total. Repeating $r$ times gives $r+1$ consecutive
points on that lattice. Inside these blocks use the same common
relabeling convention as §7, with $d$ now the offset before the
eleven sites. For even $d$ the one-based lists relative to $d$ are
$(1,5,8,9,11)$ and $(1,5,6,7,11)$. For odd $d$ they are
$(3,5,9,10,11)$ and $(3,5,7,8,11)$. The same XOR proof applies.
Prepending an active singleton and using a zero tail gives strong
examples for every repetition count. Section 7 attains the separated
bound by the same argument with one four per block.

One can use these two-four blocks throughout the progression
construction of §7 instead. Take $18R+4<(\epsilon/4)\log_2 p$,
replace $R$ by $2R$ in the product exponents and $17R$ by $18R$
in the binary width. The bound $G_0=o(W)$ remains valid since
$25^R<W^{0.13}$. The step in the scaled count is then
$2A5^{K-2}$ for the new total $K$. The two choices of construction
may give different gap multipliers.

## 9. Actual minimum steps at almost every prescribed gap

**PROVED.** For some constants $c,\delta>0$, except for
$O(X^{1-\delta})$ integers $x\in[X,2X)$, simultaneously for every
$1\le K\le c\log_2 X$ the following hold.

1. With $K$ separated fours one can realize $K+1$ consecutive $h$
   values on the first lattice of (7), all at $P=x$.
2. For $K\ge2$ allowing touching fours, one can realize
   $\lfloor K/2\rfloor+1$ consecutive $h$ values on the second
   lattice, again at $P=x$.

Within each progression $g,f,P,Q,S,T$ as well as both contact
weights and both Nim sums are fixed. Each $h$ counts actual apex
paths. Under attachment the steps multiply by $A_i$, and the three
gaps and the sevenfold transfer persist. These statements concern
the existence of progressions at prescribed $x$. Their starting
heights are free. In particular **2, 10 and 50** all occur as actual
steps in the apex count at the same typical $x$, at different
products. The conclusions do not prescribe $Q$ independently.

**Construction.** In the separated case use $K$ successful
sixteen-site blocks from §7, with binary width 17. In the second
case use $\lfloor K/2\rfloor$ successful blocks from §8 of binary
width 18, and if needed one §7 block for odd $K$, frozen at one
resolution. The guards separate all blocks.

Here is the reverse decoder. Start at $y=x$, $j=K$ and remove one
compulsory final singleton with bit $x\bmod2$, changing $y$ to
$(x-5^j(x\bmod2))/2$. To place a block of binary width $w$ and
product $5^a$, test whether
$$
               y\equiv 5^{j-a} P_{\rm block}\pmod{2^w}.
$$
If successful subtract the right side and divide by $2^w$, and
decrease $j$ by $a$. Otherwise take a chain of width $w$ and digit
$5^{-j}y\bmod 2^w$, subtract $5^j$ times that digit and divide
by $2^w$. This leaves $j$ unchanged. Stop a quota once reached.

With $n=\lfloor\log_2 X\rfloor$, allow $\lfloor n/80\rfloor$
trials for each required kind. On uniform low bits the trials have
success probability $2^{-w}$ conditionally on all earlier trials,
by the unit-slope property of the
[adaptive decoder](chan-pak-adaptive-gap.md#2-an-adaptive-decoder-and-a-large-integer-fiber).
Take for example $c=2^{-27}$. For either kind the quota is below
half the mean eventually, so failure has probability exponentially
small in $n$. For integer intervals the discrepancy in the distribution
of these low bits is exponentially small too, since at most
$1+36\lfloor n/80\rfloor$ bits are read. A union bound over the
two families and all $O(n)$ quotas still leaves a power saving.
At completion $x=2^w y+P_{\rm suffix}$ with $w$ now the total
binary width and $0\le P_{\rm suffix}<2^w$. The residual is
positive and its binary chain starts with a contact. This proves
strength after attachment. Resolve the independent switches only
after all positions are known. The two lattices in (7) are thus
attainable with the stated common data.

### A literal no-adjacent-ones version

For a separate, fully legal family take the directed five-vertex
tournament with bit rows $(6,12,24,17,3)$ and masks 9 and 6.
Both have $(g,f,P,Q,S,T)=(15,120,42,63,6,9)$, and their $E$
values are 8 and 10. Relabel local indices by $(0,1,3,2,4)$.
The two contact lists relative to the preceding offset are $(1,3)$
and $(2,4)$. At an odd offset these pairs have identical XOR.
Indeed the two absolute pairs have the form $(2a,2a+2)$ and
$(2a+1,2a+3)$. Start with a contacted singleton and then use
blocks consisting of two initial zeros, the five sites and one
final zero. The offsets are odd and both contact rows are legal,
including across boundaries and at $\ell$. A choice of $r$ such
blocks gives $r+1$ consecutive heights at step $2\cdot15^{r-1}$
with the same gap. Alternatively take **one** such block and
append $K$ uncontacted fours. It gives a legal pair with step
$2\cdot5^K$ for every $K\ge0$. These legal examples do not
assert the almost-everywhere quantifier in this section.

## Reproduction

Run `python3 -B 04-computation/experiments/chan_pak_recursive_interval.py`.
The checker enumerates all one-four masks through nine sites, checks
the five-digit permutation and order against the profile recurrence,
and tests the balanced chunks and the signed construction with
absolute Nim positions. It also verifies the one-four and two-four
switches, the determinant digit on every word of one to three tiles
(6,174 words), and the legal family through eight blocks. The 240
seeded reverse tests insert successes among random fallback digits
to exercise the exact decoder. These are functional tests, with no
statistical estimate of the exceptional set. The inverse list kept
the true readings in all 5,488 active-first words of at most three
tiles at the lower unscaled nine. The unbounded statements
use the proofs above.
