# Working backwards from a tournament answer at every finite modulus

**PROVED.** Let $B$ be any nonempty tournament. Write $H(B)$ for its ordinary
number of directed Hamilton paths and $f_j(B)$ for the number of ordered
covers by $j$ nonempty directed paths, singletons allowed. Set

$$
 G(B)=\gcd_{1\le j\le |B|}(j-1)!\, f_j(B).
$$

Require a strong tournament $T$ to contain $B$ as a proper homogeneous
block. Each outside vertex must see the whole block in one direction.
For **every** positive modulus $m$ the exact set of attainable residues is

$$
 \boxed{\{z\bmod m:\ \gcd(m,G(B))\mid z,\quad z\text{ odd if }2\mid m\}.} \tag{1}
$$

In fact for fixed $B,m$, every such residue occurs within
$O_{B,m}(X^{\log_3\sqrt6})$ of every sufficiently large real $X$, on
$O_{B,m}(\log X)$ vertices. No assumption on the factorization of the
target is required. The construction starts at its requested residue.

The [universal content theorem](../session197/path-polynomials/UNIVERSAL_MODULE_CONTENT.md)
gives the gcd over all contexts. A gcd alone only describes the integral
span. Here one **actual** strong context realizes each permitted residue.
The [modular context theorem, §4](../session197/modular-contexts/PROOF.md)
computes 49 and 685 classes at 5 and 7. We obtain
$2p^{(p-1)/2}-1$ for every odd prime $p$ and give the corresponding
probability statement. We use unrestricted physical controllers. No short
word claim in the earlier two-wrapper alphabet is intended.

## 1. Which numbers must a block remember?

Use the polynomial
$$
 P_B(x)=\sum_j f_j(B)\binom{x}{j}.
$$
At nonnegative integers this counts covers by $x$ ordered slots allowing
empties. It has integer coefficients because the $j$ nonempty paths can be
permuted freely. It vanishes at zero and satisfies $P_B(-x)=(-1)^{|B|}P_B(x)$.
Indeed read a permutation of the vertices into slots, separating every
backward adjacency. With $b$ such adjacencies the term is
$\binom{x+|B|-1-b}{|B|}$. Reversing the permutation replaces $b$ by
$|B|-1-b$, proving the assertion as a polynomial identity.

Use the coordinates $b_i=(i-1)!P_B(i)$ for $i\ge1$. Their gcd is $G(B)$.
The binomial evaluation matrix from $(j-1)! f_j$ to $b_i$ is lower
unitriangular and integral, including the extra rows after $|B|$.
Every Hamilton count with $B$ intact is divisible by $G(B)$.
Cut a path into maximal $B$ runs. With $j$ runs, permute the $j-1$
nonempty exterior excursions freely and fill the runs by any ordered
$j$-cover. This proves necessity in (1), using the usual tournament
oddness theorem for the parity condition. See also the
[fixed-exterior independence calculation](chan-pak-exterior-questions.md).

## 2. Independent choices at the finite places

**Slot prescription lemma.** Specify the parity of the order. At any
finite set of odd prime powers $q=p^a$ (one per prime), prescribe
arbitrary values of $P(1),\ldots,P(t_p)$ modulo $q$ where
$1\le t_p\le(p-1)/2$. At 3 one may additionally prescribe $P(2)$
provided $P(2)\equiv(-1)^N P(1)\pmod3$, with $N$ the order.
One may also prescribe any odd value of $P(1)$ modulo a power of two.
All choices can be realized at once by a strong tournament consisting of
a transitive chain and a single extra vertex. There is a fixed finite
middle length depending only on the prescribed moduli and depths,
and arbitrary exterior words can be kept, with initial bit 1 and final
bit 0. The parity can be set by one padding site in the middle.

To prove it write $w_i$ for the wins of the extra vertex, $0\le i<n$,
$N=n+1$. The directed cycle from the apex along the entire chain and
back proves strength. For $d=j-i-1$ one has
$$
 P_w(z)=z^N+\sum_{i<j} w_i(1-w_j) z^{n-1-d}
                   ((z+1)^d+(z-1)^d).                         \tag{2}
$$
For one slot, splitting a path at the apex gives
$1+\sum_{i<j} w_i(1-w_j)(2^d+[d=0])$ as in the
[one-apex compiler](chan-pak-one-apex-all-modulus-buffered-bit-compiler.md).
For an elementary check, besides the two possible end insertions, count
paths whose last pre-apex site is $j$ and first post-apex site is $i$.
For $i<j$ there are $2^d$ assignments. For $i>j$ the sites must be
adjacent. The end terms and the adjacent rises total one plus the
adjacent falls, by telescoping. For $z$ slots choose the apex color
and independently color every chain site. Only its own color contributes
an inversion. Each intermediate vertex has total weight $z+1$ for
the power-of-two term and $z-1$ for the adjacency term. This gives (2).

At odd places and the indicated positive $z$ use $Y_z=P_w(z)/z^N$.
Each inversion contributes $z^{-2}(r_+^d+r_-^d)$ with $r_\pm=1\pm1/z$.
Take a common gap $h$ divisible by all $\varphi(q)$, with $h-D$ greater
than every exponent $a$ plus two, where $D=\max t_p$ including the
optional second coordinate. A switch moves a one from position $h$
to position 0 in a local interval indexed from 0. Its interior is zero,
except possibly for one fixed one at offset $j$, $1\le j\le D$.
Write $j=0$ for no interior one. Use at least $\max a+2$ preceding
zeros and following ones as buffers.

Every exterior term cancels in the difference. For a unit ratio,
exponents differing by $h$ give equal powers. For a nonunit both
terms vanish by the buffers. Thus disjoint switches act additively.
For a single ratio the bare increment before multiplication by $z^{-2}$
is $\sum_{i=0}^{h-1}r^i$, zero for unit $r$ since $1-r$ is a unit,
and $1/(1-r)$ for nonunit $r$. An interior one adds
$$
                       r^{h-j-1}-r^{j-1}.                      \tag{3}
$$
This removes the inversion ending there and adds the inversion starting
there. The bare switch gives one on $H=P(1)$ and zero on all other
ordinary requested rows. The extra row at 3 is treated below.

### Rank at ordinary rows

Work first modulo $p$ and put $t=t_p\le (p-1)/2$. For $2\le z\le t$,
the response at offset $j$ equals
$$
  \psi_z(j)-\psi_{z-1}(j),\qquad
  \psi_s(j)=\frac{r_s^{-j}-r_s^j}{s(s+1)},\quad r_s=(s+1)/s .
$$
For $s=1,\ldots,t$, the values $r_s+r_s^{-1}=2+1/(s(s+1))$ are
distinct. Equality at distinct indices would require $s+s'+1=0$
modulo $p$, impossible in range. After removing the factor
$r_s^{-1}-r_s$, the numerator is a monic polynomial of degree $j-1$
in that sum by the second-order recurrence. Thus the rows of
$\psi_s(1),\ldots,\psi_s(t)$ are independent by Vandermonde, except
that the last row is zero if $2t+1=p$. In that case the preceding
$t-1$ rows remain independent. In either case the $t-1$ consecutive
differences are independent. The bare switch restores the first
coordinate. A nonzero minor modulo $p$ is invertible modulo $q$.

### The exceptional second coordinate and mixed moduli

At 3 the bare and offset-one columns on $(H,Y_2)$ are exactly
$$
             (1,-1/2),\qquad (-3/4,0) \pmod{3^a}.
$$
Here $3/2$ is a nonunit and $1/2$ a unit. The determinant is $-3/8$.
Eliminating the first row leaves one factor of three, precisely the
necessary parity congruence. In particular the loss is one ternary
digit even at arbitrarily high precision.

Let $2^u$ be the dyadic modulus, possibly one, and $M$ the product of
the odd prime powers. Increase both buffers to at least $u+2$.
Allocate all sites before reading a baseline. As in the one-apex
compiler, initial bare switches of gaps $i=1,\ldots,u-1$ change
$H$ by $2^i\bmod 2^u$. Use them to set $H$ first. For each long
type reserve $2^u(M-1)$ switches. Their dyadic increments are identical
within a type since the buffers kill all exterior terms. Use them
in batches of $2^u$. This multiplies each odd-place column by a unit.
Solve the linear systems above from the actual baseline, then use
the Chinese remainder theorem on the **number of batches of each
type**. This uses the same word at all places. It proves the lemma.

## 3. Dimension gives a probability after fixing the sample space

Call two blocks equivalent at $p$ if all one-hole tournament contexts
give equal counts modulo $p$. By the
[context theorem, §§1,4](../session197/modular-contexts/PROOF.md),
this is exactly equality of their polynomial functions $P$ on
$\mathbb F_p$. Indeed the matching test contexts recover
$(j-1)! f_j$ triangularly. For $j<p$ these factorials are units,
and for $j\ge p$ the $j!$ in $f_j$ makes the coordinate vanish.
Evaluation on $0,\ldots,p-1$ is also triangular.

For each order parity every possible function of that parity vanishing
at zero is realized by the lemma, since the first $(p-1)/2$ arguments
determine all others. The parity spaces intersect only in zero.
So there are exactly $2p^{(p-1)/2}-1$ untagged classes, all with strong
representatives. At squarefree odd $M$, one order parity works across
all primes at once. The exact number becomes
$2\prod_{p\mid M}p^{(p-1)/2}-1$. In particular assigning parity
independently at each prime would overcount.

**Probability theorem.** Fix the odd powers and ordinary row depths in
the lemma, and any initial and terminal guards ensuring strength.
Sample $k$ fair independent binary sites in between. For each particular
admissible profile the probability of that answer is
$$
       |\mathcal V|^{-1}+O(\exp(-c k)),\qquad
       |\mathcal V|=\prod_{p}q^{t_p}.
$$
If using the optional second row at 3, include $t_3=2$ in the product
and divide it by three. Constants depend on the fixed local data, not
on the guard lengths or values. In particular for a single prime at
full depth a specified profile of the given parity costs
$(p-1)\log(p)/2$ nats in the limit.

To see this, use normalized coordinates. Their allowed tuples form
a finite additive group, with $Y_2=H\bmod3$ when needed.
Partition the middle into disjoint windows of a common length $l$,
cycling through the switch types, buffers included. In each window
expose its word unless it is one of the two strings of its assigned
type. In that case expose only that fact, leaving a fair hidden bit.
For any nontrivial character some increment is visible since the
increments generate. Conditional averaging at that type contracts
by at least the factor given by an upper bound $\cos(\pi/M)<1$
on the absolute average of the two phases ($M>1$). The chance of
hiding is $2^{1-l}$ independently in those windows. Thus the
character average has magnitude at most
$$
 [1-2^{1-l}(1-\cos(\pi/M))]^{\lfloor k/(l(D+1))\rfloor}.
$$
Finite Fourier inversion proves the claim. One may equally work
inside any fixed preassigned longer word. This is probability on
presentations, with no assumption that different words have different
integer counts. The [odd-conductor estimate](chan-pak-odd-conductor.md)
allows growing moduli for a different scalar observable.

## 4. Reverse construction inside a prescribed block class

Write $P$ for the current polynomial. Form the cyclic enclosure
$current\to x\to W\to current$, with $x$ a singleton, and write
$C$ for $P_W$. It is strong even if the input blocks are not.
Every earlier block remains homogeneous. For $i\ge1$,
$$
 b'_i=(C_{i+1}-C_i)b_{i+1}
    +i(3C_i-C_{i+1}-C_{i-1})b_i
    +i(i-1)(C_{i-1}-C_i)b_{i-1},                               \tag{4}
$$
where $C_i=C(i)$ and the last term is omitted at 1.

Indeed choose the slot of $x$ in $i$ ways. Cut that slot at $x$.
In each other slot the $W$ run precedes the current run, either
possibly empty. For occupancy of the current block left and right
of $x$ equal to $00,10,01,11$, the respective products are
$$
 P(i-1)C_i,\quad (P(i)-P(i-1))C_{i+1},\quad
 (P(i)-P(i-1))(C_i-C_{i-1}),\quad
 (P(i+1)-2P(i)+P(i-1))(C_{i+1}-C_i).
$$
A left $W$ run needs a left current run and a right current run
needs a right $W$ run. This proves (4). Separately an ordinal
singleton on the right multiplies each $b_i$ by $i$ since it
can go at the end of any slot.

Fix $G=G(B)$ once, and compute separately at each odd $p^a\Vert m$
with $v_p(G)<a$. Call the first nonzero index of $b_i/G\bmod p$
the index at $p$. It exists initially by the gcd identity and is
at most $|B|$. All later entries remain divisible by $G$.
We will bring every index to one on the **same** block.

* In an odd step take $C(y)=y$ as a function modulo each prime with
  index $i>1$. Then the first nonzero coordinate moves exactly to
  $i-1$, even if $i$ is a multiple of $p$. At a solved prime
  $p\ge5$ put $C_1=C_2=1$ and extend to an odd function vanishing at
  zero. The first coordinate doubles. While 3 is unsolved use these
  odd steps with $C(y)=y$ at 3 too.
* Once 3 is solved or absent, use even steps for the outstanding
  primes $p\ge5$. At solved primes use the even function equal to
  one away from zero and zero at zero. This doubles the first
  coordinate, also at 3. At index $i>1$ use $C(y)=y^2$ unless
  $2i=1\bmod p$. The decrement coefficient is $2i-1$. In the
  exceptional case use the same even function equal to one away
  from zero. All three arguments $i-1,i,i+1$ are then nonzero.
  Equation (4) holds the index in place with multiplier $i$.
* If all outstanding indices satisfy $2i=1\bmod p$, take an odd step.
  At 3 this gives $b'_1=b_1+b_2\bmod 3G$ in the sense of reduction
  after dividing by $G$. If this would vanish, first append one
  ordinal singleton. It replaces the sum by $b_1+2b_2$, nonzero
  after division modulo 3. The singleton does no damage since every
  current index is a unit at its own prime. The odd step now
  decreases every outstanding index.

Each step uses the slot prescription lemma with one common order
parity, possibly different functions at different primes. Do not
take an even step when every outstanding prime would stall.
The sum of indices minus one per prime drops at each enclosure.
At termination $h=P(1)$ satisfies $\gcd(h,p^a)=\gcd(G,p^a)$
for every odd power dividing $m$. This includes ignored primes
because $G$ still divides $h$.

**Final readout.** Write $k=P(2)$ and $m=2^u M$ with $M$ odd.
For odd places solve $2h a=z\bmod M$, possible by (1).
Choose a last controller of even order with $C_1=C_2=a\bmod M$,
which obeys the condition at 3. Simultaneously require
$C_1=z/(3h-k)\bmod 2^u$, possible since $k$ is even and $h$ odd.
Append to the controller a chain of $s$ sinks in ordinal order
with $s$ even, $s\ge u$, $2^s=1\bmod M$. This keeps $C_1$ and
multiplies $C_2$ by $2^s$. For $u=0$ one may take $s=0$.
Now (4) at one reads
$$
             H=(3h-k)C_1+(k-h)C_2.                             \tag{5}
$$
It gives the requested residue at every place and proves (1).

**Why the singleton matters.** For the chain word 10001110110110,
$G=5$, $P(1)=5225$, $P(2)=2323300$, $P(3)=190922595$.
At modulus 75 the index is one at 3 and three at 5. The direct
odd step loses the first coordinate at 3, and an even controller
cannot advance the index at 5 since $C(2)=C(3)$ there. The checker
inserts the singleton, then reaches 40 modulo 75 in three cyclic
enclosures including the final readout. It rejects 23 modulo 75.

## 5. Archimedean size on this very construction

Fix everything through the last step except the one-apex controller
word $w$. Keep its middle length $D_0$ fixed and odd, including any
parity padding, and reserve $r$ bits at each end. Thus $n=2r+D_0$.
For $\rho=2/3$, put
$$
 U=\sum_{i=0}^{r-1} w_i\rho^i,\quad
 V=\sum_{i=0}^{r-1}(1-w_{n-1-i})\rho^i.
$$
From (2), uniformly over the middle,
$$
 P_w(2)=2\cdot 3^{n-2}\big(UV+O(\rho^r)\big)+O(n^2 2^n).
$$
Indeed the $3^d$ term factors across the two guards exactly. Missing
pairs lie in geometric tails. Also $P_w(1)=O(2^n)$ by summing the
inversion weights by distance. Since $k\ge2h>0$, (5) now gives
$$
 H=A 3^{n-2}\big(UV+O_{B,m}(\rho^r)\big),\qquad
                  A=2^{s+1}(k-h)>0 .
$$

The two guard sums each approximate every point in $[1,3]$ to
$O(\rho^r)$ with first digit one. The infinite unrestricted sum
fills $[0,3]$ since the two first-digit intervals overlap, and
fixing a first one leaves $[1,3]$. Use a greedy expansion and truncate.
The products therefore cover $[1,9]$ to the same precision. Adjacent
scales differ by nine, exactly this ratio. Choose the scale and the
two ends from $X$ first, then recover the middle for the residue
using the actual baseline. This gives the stated error since
$3^n\rho^r\asymp X^{\log_3\sqrt6}$. For the greedy reader compare
[the ternary guards](chan-pak-guarded-height-windows.md).

## Reproduction and boundary

Run the [standard-library checker](../04-computation/experiments/chan_pak_independent_questions.py).

    python3 -B 04-computation/experiments/chan_pak_independent_questions.py

**FINITE-EXACT.** It compares (2) to subset counting through six bits,
and the cyclic operator to actual covers for every pair of words of
lengths one to three. It checks rank through 101, every tagged profile
at 3, 5 and 7, mixed prime powers, the stall example, impossible targets
and guard estimates. The two evaluation paths use (4) and the four
slot cases independently of the schedule. Long words are evaluated
by the exact inversion recurrence without listing their paths.

**OPEN.** The ratio of the integer error to the modulus is uncontrolled
when the modulus grows. Even $B$ a singleton permits residue 7 at every
finite modulus, though 7 is impossible as an actual count. Thus this
local-to-global problem survives full simultaneous slot control. The
[three-tenths theorem](chan-pak-two-root-window.md) is a smaller error
with different constraints. Neither estimate establishes Chan–Pak.
