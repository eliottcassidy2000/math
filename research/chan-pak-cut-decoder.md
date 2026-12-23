# Completing the determinant list by cutting from both ends

**PROVED.** The [inverse list](chan-pak-recursive-interval.md#8-an-integer-obstruction-from-the-determinant)
can be made into an **exact** polynomial-bit-time test for every
prescribed gap multiplier $x>0$ and every prescribed target $N$ prime
to five in the singleton and four construction. This includes $p$
and $7p$ for every prime $p\ne5$. It counts witnesses, returns a
word when one exists and detects a missing $E$. The contact weight
and Nim sum may be prescribed, and no-adjacent-ones can be imposed.
The test permits touching fours. There is no assertion it always
returns a witness, even with $x$ free.

For a general fixed finite alphabet we give a parameterized extension
in §3. Section 4 constructs four types of blocks on which the inverse
has a closed form. It has exactly $2^r$ histories, their height
multiplicities are coefficients of a single product, and both
saturated intervals and internal holes occur. The
[173-digit example](chan-pak-empty-center.md) shows why an actual
integer target can fail even with unrestricted ordinary tournaments.

**Inheritance and scope.** The anchor is the integer height at the
prescribed answer. The [old bracket](chan-pak-same-gap-bracket.md)
and its [recursive refinement](chan-pak-recursive-interval.md)
give two signs while leaving a hole. The determinant discards the
order and attachment data. Following the
[hidden second coordinate and lifetime rules](../00-navigation/META-PATTERNS.md#find-the-hidden-second-coordinate-in-a-nearly-true-theorem),
keep the opposite reading at each cut and the endpoint where two
fours meet. The other two directions are rigidity under Zeckendorf
legality and new freedoms inside sixes. We count named words with
the specified labels, with no quotient by tournament isomorphism.

## 1. The two residues pin the cut

Use the [ordinal profile](chan-pak-primitive-port-growth.md#the-two-readings-of-an-ordinal-word)
$(g,f,P,Q,S,T,E)$ and $h=g+P-S-E$. In the last-site construction
with terminal slot counts $(\alpha,\beta,\gamma)$ require
$$
   N=(\alpha+\beta)h+\beta(g+S)+(-2\alpha+\beta+2\gamma)x,
       \qquad P=x.                                                  \tag{1}
$$
The first ordinary component must contain a contact for a strong
host. This is also sufficient since each component is strong, the
contacted apex reaches the first component, and the last site
reaches the terminal which beats both apices. Throughout this note
the alphabet consists of nonempty strong ordinary components with
their chosen markings. Use the singleton and the unique strong four
until §3. We allow any fixed nonempty terminal.

Fix a candidate $(g,f,x,Q)$ and a cut $LR$. Suppose the product
pairs $(g_L,f_L),(g_R,f_R)$ are known. The identities
$$
     x=f_R P_L+g_L P_R,\qquad Q=g_R Q_L+f_L Q_R                       \tag{2}
$$
determine **all four** readings of the two pieces. Here $g_i$ is a
power of five, $f_i$ a power of two. Take
$$
 P_R=x g_L^{-1}\bmod f_R,\qquad Q_L=Q g_R^{-1}\bmod f_L
$$
as least nonnegative residues, with zero for modulus one.
They must equal the actual integers since $0\le P_i,Q_i\le f_i-g_i$.
Then (2) gives $P_L,Q_R$. Reject any impossible range.

Thus each grid point $(a,b)$ of used singletons and fours has at
most one feasible prefix pair. Here $g_L=5^b$, $f_L=2^{a+5b}$.
A horizontal or vertical step appending a tile $i$ must update it to
$$
       (f_iP_L+g_LP_i,\ g_i Q_L+f_LQ_i).
$$
This already identifies its intrinsic marking because the possible
$P_i$ are distinct for each tile type. Even without this last fact,
retaining every matching transition would work.

**What remains.** At each grid point propagate $S_L,T_L,h_L$.
The first tile initializes its own profile. For later tiles
$$
 \begin{aligned}
 S_{Li}&=g_L S_i,\qquad T_{Li}=T_Lg_i,\\
 h_{Li}&=g_i h_L+g_L(h_i-g_i)+P_L Q_i+S_L T_i .                     \tag{3}
 \end{aligned}
$$
Equivalently one could retain $E_L$ instead of $h_L$. The last
term remembers precisely the interaction erased by multiplying
the two products. Store multiplicity and a representative for each
state, adding multiplicities on collision. Induction on the number
of tiles shows that every accepted path is an actual word and every
word contributes exactly once. For the converse, the forced cuts
and transitions are all necessary by (2), while the final full
profile and (1) are checked as equalities. The tests never promote
a compatible pair of residues to an actual path.

To track the first apex keep the last bit, total weight and XOR
of one-based occupied positions. The next bit offset is $a+4b$.
If required reject a neighboring pair of ones within or across
tiles. The second apex has just the external site $\ell$, whose
position is determined by the total length. A fixed local labeling
permutes each tile's physical mask without changing any intrinsic
reading. If alternative labelings are admitted as separate named
choices they can be added to the menu.

## 2. Why the cost is polynomial, including at multiples of five

Put $L_0=1+\lfloor\log_2 x\rfloor$. First activity gives
$x<f\le32x/5$. For $g=5^K$ and a candidate $f$, the final $S$ has
boundedly many choices. Equation (1) forces $h$, which must be an
odd integer. The determinant estimates for the whole word give
$$
        |hf-xQ|=O(L_0 gf),\qquad
        hf\equiv xQ\pmod{5^{\max(0,K-2)}} .                         \tag{4}
$$
If $5\nmid x$, these conditions leave $O(L_0)$ candidates for $Q$
per $K,f,S$. If $5\mid x$ and $K\ge3$, (4) forces $5\mid h$.
Also $5\mid g,S$, since the last tile contributes at most one
factor of five to $g$. Therefore **$5\mid N$**, impossible here.
For $K\le2$ the interval alone gives $O(L_0)$ choices. Thus the
$O(L_0^2)$ list bound holds for *all* $x$ when $5\nmid N$.
If solving (1) for $7p$ with the sevenfold companion, one can
also divide out seven and use the original terminal.

There are $O(L_0^2)$ grid points per candidate. At each one the
same determinant estimate on the prefix forces $h_L$ into an
interval of length $O(L_0 g_L)$ in a single class modulo
$5^{\max(0,b-2)}$ because $f_L$ is a unit there. This leaves
$O(L_0)$ possible heights. Both normalized boundary counts $S_L/g_L$
and $T_L/g_L$ belong to fixed finite sets. It follows that
$O(L_0^5)$ state updates suffice over the whole inverse list, or
$O(L_0^7)$ with the two growing digital statistics. These are
bounds on transitions in the state graph. For example balanced
search trees add a logarithmic factor for dictionary operations.
All integer lengths, including those of multiplicities, are
polynomial in the input bit length, since there are at most
exponentially many words in $L_0$. This also proves an exact
polynomial-bit-time witness algorithm.

The [legal inverse](chan-pak-legal-inverse.md) gives a stronger
structural conclusion in its setting. There is then only one
possible $E$ at fixed $(g,f,P,Q)$, even across arbitrary local
relabelings. This need not hold for the unrestricted decoder.

## 3. A suffix determinant when products share primes

Use any fixed finite alphabet. Set $B=(\operatorname{lcm}_i g_i)^2$.
Then $g/\gcd(g,B)$ divides $hf-PQ$ by the
[adjacent product bound](chan-pak-recursive-interval.md#8-an-integer-obstruction-from-the-determinant).
The same bound holds on prefixes and suffixes. There is an extra
test involving the **target** $h$ and the current residual $Q_R$,
even when (2) cannot be inverted uniquely
$$
                  f_Rh\equiv x Q_R\pmod{g_R/\gcd(g_R,B)}.            \tag{5}
$$
Indeed
$$
 f_Rh-xQ_R = g_R f_R(h_L-g_L)
           +g_L(f_Rh_R-P_R Q_R)+f_R S_L T_R.
$$
The middle term has the asserted divisibility. The last does too
since $T_R/g_R$ is the normalized $T$ of its first tile. The
empty suffix has trivial modulus.

Here are precise size bounds for a fixed total product pair. Write
$d=\gcd(x,g)$. Only $O(L_0 d)$ total opposite readings remain
from the interval and determinant, since $f=O(x)$ by first
activity. At any split of the products there are at most $d$
possible $P_R$ from the first equation of (2). Indeed
$\gcd(g_L,f_R)\mid x$ and also divides $g$. For the opposite
reading, (2) places $Q_R$ in an interval of length at most $g_R$,
and (5) leaves $O(Bd)$ possibilities there. These choices force
$P_L,Q_L$.

**The order of shared primes matters.** A direct use of the
determinant on $L$ could lose a large factor $\gcd(g_L,f_L)$.
Instead cut the word a bounded number of extra times. For each
prime $\ell$ in the fixed menu's product support, isolate the
first tile where the cumulative $g$ valuation exceeds $v_\ell(x)$,
if such a tile occurs. Before this tile the total $g$ valuation
at $\ell$ is at most $v_\ell(x)$. After it the remaining $f$
valuation there is at most $v_\ell(x)$ by the first equation of
(2) at the crossing. Consequently in **each** uninterrupted
piece $J$ we have
$$
                       \gcd(g_J,f_J)\mid d .
$$
This also works on a partially generated prefix. At a crossing
inside it, the decoder has already tested (2) with the full
remaining products, so no actual completion is needed for the bound.

For the finitely many cuts in this partition, specify the prefix
products and readings. Their incremental pieces have fixed products
and readings by cancellation in (2). For every uninterrupted piece
the determinant now leaves $O(L_0 B d)$ possible heights, by its
real interval bound and reduction modulo
$g_J/\gcd(g_J,B)$, losing at most $\gcd(g_J,f_J)$ on division.
Isolated tiles and normalized boundary data cost only boundedly
many choices. The number of possible products is polynomial in
$L_0$ because the alphabet is fixed and word lengths are $O(L_0)$.
Thus there are only polynomially many prefix states in $L_0,d$
for a fixed menu. This accounts also for unsuccessful branches
reaching a partial prefix before rejection.

**Consequence.** The exact decision and witness count are
polynomial in $L_0,d$ and the input bit lengths, with menu-dependent
exponents. For a search over all products one may take the largest
$d$ encountered. In particular bounded valuations of $x$ at the
finite set of primes supporting the $g_i$ suffice, even with all
strong types through order six. The proof does not give a small
exponent for a large menu. In the [six-component gap obstruction](chan-pak-six-obstruction.md)
one can impose the additional unit conditions at $23,29,31,43$
to achieve this, since only at most five first digits per such
prime have been excluded by the other forms. These four primes
are coprime to the scaled $A$ and to $18369\cdot13783$.
For large $d$ no polynomial cost in $\log d$ alone is claimed.

## 4. Exact fibers for touching fours, with all choices retained

Here is a set of examples where every possible $E$ can be written
down. Each block has seventeen ordinary sites. Start with singleton
bits $10$, put two ordinary fours among eleven sites, and end with
four singleton zeros. The mask on the eleven sites has its **low**
bit first, and the starts are zero-based inside those eleven. Each
row has two resolutions with $g=25,f=2^{19}$ and $S=T=0$.

| $d$ | first starts, mask | second starts, mask | $P$ | $Q$ | first $E$ | second $E$ |
|---:|---|---|---:|---:|---:|---:|
|1|0,7 and 913|0,4 and 1201|294544|505026|10766|10764|
|2|0,7 and 587|3,7 and 569|339152|515114|5876|5872|
|3|0,7 and 715|3,7 and 697|339552|507946|10518|10512|
|4|0,7 and 1739|3,7 and 1721|340032|498730|16522|16514|

**PROVED with the finite tests below.** Prescribe any type
sequence $d_1,\ldots,d_r$ from this table and take the resulting
$(g,f,P,Q)$. Among **all** singleton/four words at these four
readings there are exactly $2^r$ intrinsic marked words. Take
the all-first height $h_*$ and set $J=2\cdot25^{r-1}$. At
$h=h_*+Jj$ the exact word count is
$$
                [z^j]\prod_{i=1}^r(1+z^{d_i}).                   \tag{6}
$$
Each word is strong-compatible. One predetermined labeling
schedule gives them all the same contact weight and Nim sum.

This is an exact ordinary-integer inverse. At a target first
require (1) to give an integer $h$ with $S=0$, then require
$j=(h-h_*)/J$ integral and the coefficient in (6) positive.
For a full interval, sort the steps. Each step must be at most
one plus the sum of its predecessors, a necessary and sufficient
condition by adjoining a translate of the interval already filled.
Thus a beginning $1,2$ suffices for every continuation. The types
$2,3$ alone leave unit 1 missing despite having gcd one.
A string of type 1 gives $r+1$ heights with binomial multiplicities.
All have the optimal unit $J$ for the touching-four determinant
lattice in the sense that (6) is measured in that unit. The support
need not contain two consecutive units.

### Why no other words intervene

At one block the cut decoder finds exactly the two listed words
for each type. For two or more blocks take the first two as a
reference prefix $(G,F,X,Q_0)$, computed from first resolutions.
For a competing prefix $(g',f',p',q')$ apply the following three
necessary tests
$$
 \begin{aligned}
  p'F &<(X+G)f',\qquad X f'<(p'+g')F,\\
  p'F-Xf'&\equiv0\pmod{\min(g',G)},\\
  q'G-Q_0g'&\equiv0\pmod{\min(f',F)} .
 \end{aligned}                                                   \tag{7}
$$
Indeed the full $P/f$ lies in both half-open real intervals with
lower endpoints $p'/f',X/F$ of lengths $g'/f',G/F$. The same
reading reduces to the first lower endpoint modulo $g'$ and to
the second modulo $G$, using powers of five and odd-prime units
$f',F$. The full $Q/g$ gives the analogous two binary reductions.

Start at the empty word and extend by every marked singleton or
four, discarding failures of (7). Stop a branch at the first
$f'\ge2^{19}$ or $g'>25$. **FINITE-EXACT.** For all sixteen
ordered pairs of reference types the only surviving stops are
the two listed words of the first type, with equality in both
product budgets. The decreasing remaining binary budget bounds
this finite tree. Any actual competitor must reach a stop.
Cancel this first block by (2) and repeat. Conversely every
resolution keeps the four readings fixed. The change in $h$
at block $i$ is $2d_i$ times the product of the other $g$'s by
(3), since its boundary readings agree. This proves (6).

### The physical labels

Use the [offset convention](chan-pak-recursive-interval.md#7-an-independent-arithmetic-progression-at-each-level)
within both fours in a block. For an even number of sites before
the block map the four indices to $(0,1,3,2)$, and for an odd
number to $(2,3,1,0)$. This rule is fixed before the resolutions.
The occupied sets differ at exactly four consecutive positions
starting at an even absolute index. Two positions are removed
and two added. The XOR of all four is zero, since each consecutive
even-odd pair has XOR one. Hence no change to weight or Nim sum.
The words allow adjacent contacts, as required by legal rigidity.

## 5. Reproduction

Run `python3 -B 04-computation/experiments/chan_pak_cut_decoder.py`.
The checker compares the complete digital and legal output maps
and target-height filter with direct enumeration for 5,488
active-first words through three tiles on the basic alphabet and
511 on a mixed alphabet containing a triangle and a strong five.
It also checks the outer candidate loop on the smaller addresses
in those tests, all sixteen finite prefix trees and the entire
multiplicity distribution for forty type-1 blocks.

The callable `complete(g, f, x, q, ...)` uses lower-case `q`
for the fixed opposite reading $Q$. It returns exact multiplicities
and one word per final state. `solve(x, target, terminal, ...)`
starts with the target itself. The terminal argument is the triple
of slot readings, including the multiplier if used. These are
fixed-gap procedures. The determinant does not choose a successful
gap or guarantee that the inverse at any proposed height survives.
