# Costs of the winner paths and the arithmetic of the two contacts

Let $q_0=3,q_1=5,\ldots$ be the consecutive odd primes. Write
$g_i=(q_{i+1}-q_i)/2$ and $A(t,x)=(D^t g)_x$, where $D$ takes adjacent
absolute differences. Orange means $A\ge2$. A six in the unscaled triangle
has $A=3$. The proposed sharp bound $A(t,x)\ge2\Rightarrow x\ge3t$
remains **OPEN**.

At a positive cell, backtrack the larger parent. Its height equals the
child's height plus the other parent's height. A tie gives a zero child.
Read forward from the seed $g_s$, using L or R for extending the current
interval of top gaps to the left or right. The sibling is the parent
other than the old interval. Only a route whose old interval wins at
every comparison is a winner path. Its exact loss is the sum of the
sibling heights. These are comparisons of actual integers. A binary
itinerary alone loses the payment sizes.
[Two-sided Pascal and the corner obstruction](../gilbreath_two_sided_pascal_corner_certificate_20261213.md)

## Why the two contacts measure different things

**PROVED for arbitrary nonnegative flanks.** Vary one marked gap $H$.
For each site keep a bit $b$ and a nonnegative number $d$. Start the mark
at $(1,0)$ and all other entries $a$ at $(0,a)$. For parents $(b,d),(c,e)$
set
$$
 b'=b\mathbin{\mathrm{xor}}c,\qquad
 d'=\begin{cases}|d-e|& b=c,\\d+e&b\ne c.\end{cases}
$$
The predicted value is $d$ for bit zero and $H-d$ for bit one. In any
finite parent-closed region, these predictions are simultaneously exact
**iff** $H$ is at least the largest $d$ on its bit-one sites. Indeed
equal phases give $|d-e|$ and opposite phases give $|H-(d+e)|$. This
proves sufficiency by induction, and a negative prediction proves necessity.
If every unmarked gap is at most $M$, the threshold through depth $t$
is at most $F_{t+1}M$ with $F_1=F_2=1$. At depth one the maxima on both
phases are at most $M$. At every subsequent step the bit-one maximum is
bounded by the sum of the previous two phase maxima and the bit-zero
maximum by their maximum. Use zero for an absent phase.

For a window extending $l$ places left and $r$ places right from the mark,
the eventual slope in $H$ is $\binom{l+r}{l}\bmod2$. It is one exactly
when $l$ and $r$ have no common set bit. This follows by factoring
$(1+z)^{l+r}$ over $\mathbb F_2$ into the factors $1+z^{2^j}$ for the
set bits of $l+r$. Each such site has a single bit-one parent. For
$H$ strictly above threshold that parent wins. Read forward, its path
takes blocks of lengths the set powers of two of $l+r$ in decreasing
order, each assigned to L or R by the partition into $l,r$. Indeed at
the largest power of two only the two extremes have bit one. Between
there and the next power the two smaller Pascal triangles are disjoint,
so the remainder follows recursively. This is an exact Nim test on the
two lengths. A site of eventual slope zero can still belong to the mark
by winner ancestry.

**Application to $113\to127$.** Use the top half-gaps at indices $20$ to
$32$ with that one value free,
$$
 (2,3,4,2,1,2,1,2,\ H,\ 2,3,1,5).
$$
Direct differencing for $H\ge6$ gives at depth four, indices $20$ to $28$,
$$
 (1,1,1,0,H-3,0,0,1,H-5).
$$
From the central $H-3$ the four left siblings are $0,1,1,1$. The four
right siblings are $0,0,1,|1-|H-7||$. Hence on that same domain
$$
 A(7,21)=H-5,\qquad A(8,20)=H-6,\qquad
 A(8,24)=H-4-\big|1-|H-7|\big|.
$$
In particular the last quantity is the constant 4 from $H=8$ onward.
The respective exact thresholds on the three parent triangles are
$5,6,8$ by the bit recurrence. The straight contact $(x,t)=(21,7)$
has $(l,r)=(7,0)$, whereas the turned contact $(24,8)$ has $(4,4)$.
Its two branches eventually cancel their common dependence on $H$.
At $H=7$ the shared first four L payments are $2,1,0,0$. One branch
pays $0,1,1$ on LLL, the other $0,0,1,1$ on RRRR. Both pass through a
six on their penultimate step, finish at two and obey $x=3t$. Another
left step on the straight path gives just one. This explains the
[observed source exception](../../../research/gilbreath_opposite_staircases_causal_source_exception_20261213.md)
without filling the unused corner of the forward cone.

### The unique gap forced by local divisibility

**PROVED for every positive integer $H$ and the displayed flanks.**
Anchor the left end of the marked gap at an odd number $q$. All fourteen
desired prime positions have the form $q+2a$ for
$$
 a\in T_H=\{-17,-15,-12,-8,-6,-5,-3,-2,0\}
       \ \cup\ (H+\{0,2,5,6,11\}).
$$
Call the tuple admissible if no prime divides at least one of these
positions for every choice of anchor. Equivalently for each prime $p$
there is a residue of $q$ avoiding zero at all positions. Then

* $T_H$ is admissible iff $H\bmod105\in\{7,28,37,58\}$.
* At $H=7$, whenever the fourteen entries are all primes greater than 13,
  **all fourteen must be consecutive**. Each intervening hole has a
  forced small divisor.
* At every larger admissible $H$, even adjoining the strictly interior
  position $q+14$ preserves admissibility. Divisibility by any finite
  list of primes alone cannot force all the holes composite in that case.

To see this, strike out $-2a\bmod p$ for each $a$ in the set. The
following allowed $H\bmod p$ lists are identical for $T_H$ and for
$T_H\cup\{7\}$. The last column gives the unstruck anchors for $T_7$.

| $p$ | allowed $H\bmod p$ | $q\bmod p$ at $H=7$ |
|---|---|---|
| 2 | all | 1 |
| 3 | 1 | 2 |
| 5 | 2, 3 | 3 |
| 7 | 0, 2 | 1 |
| 11 | all | 3 |
| 13 | all | 1, 5, 7, 9 |

No larger prime can be covered by fifteen offsets. The first five
anchor rows force $q\equiv113\bmod2310$. In $[79,149]$ the integers
coprime to 2310 are exactly
$$79,83,89,97,101,103,107,109,113,127,131,137,139,149.$$
Indeed any composite there has a prime factor at most 11. Translating
by a multiple of 2310 preserves the divisors of the omitted positions.
For $H>7$ use the enlarged tuple and the Chinese remainder theorem.
Admissibility alone asserts no prime realizations. Thus the smallest
permitted gap is also the unique one for which these local tests force
consecutiveness and the unique admissible one giving both contacts
height two. This uses the particular flanks, with no general inference
from a wheel to a lifetime bound.

## Almost every prime source pays on every route

**PROVED.** Set $L=\log X$, $R=\lfloor\log_2 L\rfloor$, with unmarked
logarithms natural. Uniformly in intervals $I\subset[X,2X]$ of length
$Y\ge X^\delta$ for fixed $0<\delta<1$, at most $O_\delta(Y/(LR))$
source primes $q_s\in I$ fail the following simultaneous assertion.

For **every** length-$R$ route from $s$, even without imposing the winner
condition, and each integer $M\ge0$, put
$$
 n=\max(0,R-\lceil\log_2(1+M)\rceil).
$$
Among the first $n$ payments discard at most $O(\sqrt{R\log R})$
of them. The rest are all greater than $M$ and pairwise more than $M$
apart. The same exceptional steps may be used for all prefixes at this
$M$. Consequently a winner path containing $k$ retained steps in such
a prefix has lost at least
$$
 (M+1)\binom{k+1}{2}.
$$
In particular a path reaching height three by step $R-O(\sqrt{R\log R})$
cannot continue through $R$ as a winner of positive height, with a
sufficiently large implied constant. Take $M=3$ and use the first retained
step after that reading. For $M=\lfloor L^\beta\rfloor$, fixed
$0\le\beta<1$, the available length is $(1-\beta)R+O(1)$.

The exceptional fraction tends to zero on the dyadic interval by the
prime number theorem. The same holds uniformly for $Y\ge X^{7/12+\epsilon}$
by [Thorner and Zaman, Theorem 1.1 and Remark 1.3](https://arxiv.org/pdf/2108.10878#page=1)
with modulus 2. For smaller $Y$ the bound is an absolute count.

### Proof by charging several endpoints

The [separated orange triangle](GILBREATH-ORANGE-DENSITY.md) freezes
one extreme endpoint. Here at every expansion compare **every new cell**
in the enlarged top interval with zero and every cell of the preceding
triangle. Let $d_j$ be the least absolute distance in those comparisons
at step $j$, starting with $j=1$. The sibling is one of the new cells,
and every earlier sibling is old. We prove the stronger bound
$$
 \sum_{j=1}^R w_j\le 6R\log_2 R,\qquad
 w_j=\max(0,R-j-\lceil\log_2(1+d_j)\rceil).
 \tag{1}
$$
Indeed if $m$ of the first $n$ steps have $d_j\le M$, these steps
contribute at least $0+1+\cdots+(m-1)$ to (1). Discard them. The
claimed quadratic cost follows by sorting the remaining integer payments.
Moreover among the first $\lfloor(1-\eta)n\rfloor$ steps there are at
most $6R\log_2 R/(\eta n)$ bad ones for $0<\eta<1$ and $n>0$.

First omit at most $2R+2$ anchors at the two ends of $I$ so the enclosing
prime window $q_{s-R},\ldots,q_{s+R+1}$ lies inside $I$. Its span,
summed over all remaining anchors, is at most $(2R+1)Y$. Each elementary
gap occurs at most $2R+1$ times **by consecutiveness**. With
$H_0=\lceil LR^2\rceil$ this discards only $O(Y/(LR))$ more anchors
by requiring span $\le H_0$.

For $k=R+2$ distinct offsets in $[-H_0,H_0]$, the number of integer
anchors in $I$ putting primes at all offsets is
$$
 \ll Y\left(\frac{C_\delta k\log R}{L}\right)^k. \tag{2}
$$
This is the uniform sieve estimate of
[the triangle argument](GILBREATH-ORANGE-DENSITY.md#a-uniform-bound-on-prime-tuples)
with its parameters changed as follows. Apply the
[arithmetic large sieve of Montgomery and Vaughan, Corollary 1](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2)
at $Q=\lfloor\sqrt Y\rfloor$, retaining primes $z=R^2<p\le U=Y^{1/(32k)}$.
Write $\nu(p)$ for the number of forbidden residues. Without the cutoff
$d\le Q$ the squarefree denominator sum is
$\prod_{z<p\le U}(1-\nu(p)/p)^{-1}$. When normalized, its expected
$\log d$ is at most $2k\log U$ by the Mertens estimates, so at least
half the mass remains. The collision loss is
$$
 \sum_{z<p\le U}(k-\nu(p))/p
 \le \binom{k}{2}\log(2H_0)/(z\log z)=o(k).
$$
The log product is therefore at least
$k\log(\log U/\log z)-O(k)$, giving (2).

Fix a route and a vector of weights. Express all positions relative
to $q_s$. Choose the initial other endpoint in at most $H_0$ ways.
At step $j$ there are at most $H_0$ choices at the fresh end. If
$w_j>0$ we can do better. Choose the new cell and older target in
$O(R^3)$ ways. The target is already known and the new value lies
within $2^{R-j-w_j}-1$ of it. At depth $h\le j$ the new endpoint
enters one gap injectively, then passes through $h$ folds of the form
$y\mapsto|y-c|$ with the $c$'s fixed. Each specified integer final
value therefore has at most $2^h$ possible endpoints. The number of
choices is at most
$$
 C R^3\,2^{R-j-w_j}\,2^j \le C R H_0\,2^{-w_j}.
$$
This last upper bound works also at weight zero. It is valid successively
even when directions alternate. Multiply the bounds, allow $2^R$ routes
and $(R+1)^R$ weight vectors, then use (2), which can ignore all
intervening primes. Dividing by $Y/L$, the count with $\sum w_j>S$
is at most
$$
 \ll L\,H_0^{R+1}(CR)^R\,2^R(R+1)^R
       \left(\frac{C_\delta k\log R}{L}\right)^k 2^{-S}
 \le 2^{(5+o(1))R\log_2 R-S}.
$$
Set $S=6R\log_2 R$. This proves (1) outside the claimed exception count.

### Sliding the anchors protects almost every whole column

**PROVED.** Fix $M,n$ as above and $0\le t\le n-2$. Write $\Delta=n-t$.
Call a column $x$ bad if some $A(h,x)$ with $0\le h\le t$ is within
$M$ of zero or within $M$ of a cell $A(k,x+d)$ with $d\ge1$ and
$k+d\le t$. Then
$$
 \#\{x:q_x\in I,\ x\text{ bad}\}
 \ll_\delta \frac{Y}{L}\frac{R\log R}{\Delta^2}.
$$
In particular for $M=\lfloor L^\beta\rfloor$, fixed $0\le\beta<1$,
take $t=n-\lceil\sqrt R\log R\rceil$. Almost every column on the
dyadic interval stays above $M$ at **every depth** through
$(1-\beta+o(1))\log_2\log X$. The same conclusion holds uniformly
in the short intervals where the prime number theorem was used above.
This reaches a larger depth than the full-triangle separation theorem,
with the weaker requirement that comparisons touch the left column and
that the other cell begin strictly to its right.

For the proof, omit the last $R$ columns of $I$. A bad $x$ forces
$d_j\le M$ at step $j$ on the all-L route from $s=x+j$ for every
$\max(1,t)\le j\le n$. Indeed the new column there is precisely $x$,
and all proposed comparison cells to its right are old. This incurs
at least $\sum_j(n-j)\ge\Delta(\Delta-1)/2$ units of charge.
No two columns use the same pair $(s,j)$. By the ordinary one-residue
large sieve, $I$ contains $O_\delta(Y/L)$ primes. Indeed, sieve
the prime anchors by the missing zero residue at primes up to
$\lfloor\sqrt Y\rfloor$. The squarefree denominator sum includes
$1/\varphi(d)\ge1/d$ for every squarefree $d\le\sqrt Y$ and is
$\gg\log Y$, since the nonsquarefree integers have counting function
at most $z\sum_{m\ge2}m^{-2}<0.65z$ up to $z$.
Use (1) for the good sources and the trivial $R^2$ for each of the
$O_\delta(Y/(LR))$ exceptional sources. The sum is
$O_\delta((Y/L)R\log R)$, proving the stated bound.

This result excludes low losses simultaneously even for routes selected
after seeing all the comparisons. It coexists with long-lived orange
triangles because a seed of size comparable with $L$ can afford these
early payments. It neither excludes exceptional sources nor continues
the charges to depths comparable to the prime index. These are separate
obstacles to the sharp staircase.

Run `python3 -B gilbreath_six_loss.py` in this directory for the
[finite checks](gilbreath_six_loss.py) of the contacts, residue lists,
spike rule and path inequalities. The asymptotic bound uses the proof
above.
