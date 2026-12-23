# The integer quotient when the one-apex blocks stay intact

**PROVED.** Even families with more than 94 percent universal admissibility
after an actual target-modulus test can systematically miss the target.
First we bound distinct heights. Then we show the high conditional density
in the very same class. The difference is between counting answers and
counting presentations of answers.

## 1. A simultaneous two-visit inequality

Write $H=H(T)$ for the number of Hamilton paths and $K=P_T(2)$ for
the number of ordered two-path covers allowing empties. Let
$T=Q[B_1,\ldots,B_r]$ be substitution in a **strong** tournament
$Q$ on $r\ge3$ vertices, with arbitrary nonempty blocks. Then
$$
  \boxed{H(T)\ \ge\
  (H(Q)-1)\prod_i H(B_i)+\prod_i(K(B_i)-H(B_i)).}                \tag{1}
$$
Equality holds for a [cyclic triangle with one singleton](riemann-chan-pak-cyclic-three-shore-path-cover-formula.md).

To see the simultaneous feature, choose any nonempty subset $S$ of
quotient vertices. There is a directed walk visiting each member twice
and all others once. For a singleton take a directed cycle through it.
If $Q[S]$ is strong with at least three members, take two laps of a
Hamilton cycle, listing each vertex twice. The cycle fact follows by
taking a longest directed cycle. Every omitted vertex must beat the whole
cycle or lose to it, by insertion. If anything is omitted, strength
forces an arc from a vertex losing to the cycle to one beating it,
allowing a two-vertex insertion.

Otherwise linearly order the strong components of $Q[S]$ from first
to last. Choose a shortest path in $Q$ from the last to the first,
say from $b$ to $a$. Its interior avoids both end components.
First traverse $Q[S]$ from $a$ to $b$ using the component order and
rotating cycles within nontrivial components. Follow the chosen return
path to $a$. Its internal vertices in $S$ now have both visits.
Starting with that second $a$, traverse the remaining second copies in
component order, skipping those already used. The first component was
untouched by the interior, so it still admits this start, and a
Hamilton path suffices in each later remainder.

In every case insert the unused vertices one at a time. Prepend or
append if possible. Otherwise there is an adjacent transition from a
vertex beating the new one to one losing to it. This works even with
repetitions elsewhere. The resulting walk has no equal neighbors.

Fill each visit by its corresponding run of an ordered path cover.
For multiplicity two there are $K_i-2H_i$ choices, for one there
are $H_i$. Both are nonnegative. Distinct subsets of doubled vertices
give disjoint path sets by reading maximal runs. For the empty subset
use all $H(Q)$ quotient paths. Expansion gives (1). The nonstrong
quotient of two forward-ordered vertices already fails the walk test.

## 2. An inverse lower bound on the quotient

Allow each $B_i$ to be **any ordinal sum of one-apex tournaments**
or singletons. An ordinal sum points all cross arcs forward. Even
arbitrary one-apex words decompose into singletons and at most one
strong one-apex word, by removing the leading zeros and trailing
ones. For $X\ge2$, the number of distinct heights at most $X$ in
this family with fixed quotient order $r$ is at most
$$
        2^{\binom r2}(2^r X)^\sigma C_\sigma^r
        \qquad(\sigma>\log_3 2).                               \tag{2}
$$
There is no restriction on the number of summands.

Indeed $K_i\ge2H_i$, so (1) gives $\prod_i K_i\le2^r X$.
At every positive integral slot number $z$, the slot polynomial
multiplies under ordinal sum by splitting each slot at the block
boundary. Consequently a multiset of summands determines the whole
polynomial and all ordered cover coefficients by binomial inversion.
These coefficients suffice for substitution by grouping maximal runs.
Permuting summands may change the tournament but leaves this entire
reading unchanged.

Give each strong word $w$ of $n\ge2$ chain bits weight $K(w)$.
Its first and last bits are 1 and 0. The single endpoint pair in the
[slot formula](chan-pak-independent-questions.md#2-independent-choices-at-the-finite-places)
already contributes at least $2\cdot3^{n-2}$ to $K$. There are
$2^{n-2}$ such words, and the singleton has weight two. The product
$$
            C_\sigma=\prod_{\rm types}(1-K^{-\sigma})^{-1}
$$
is therefore finite. It sums the inverse $\sigma$-powers of
multiset costs. Use an independent multiset for each vertex, multiply
by the cost bound to power $\sigma$, and allow every labelled quotient.
This proves (2).

In particular with $r=o(\sqrt{\log X})$ there are at most
$X^{\log_3 2+o(1)}$ distinct heights. Even
$r\le c\sqrt{\log_2 X}$ gives a power saving relative to $X$ for
$c<\sqrt{2(1-\log_3 2)}$.

For every $\epsilon>0$ and almost every prime $p$, simultaneously
for $N=p,7p$, every match $H(T)=(1+j)N$ with
$r=o(\sqrt{\log p})$ has
$$
                    j>p^{\,\log_2 3-1-\epsilon}.               \tag{3}
$$
Here the little-oh bound can be any preassigned uniform size limit.
For $p\in[X,2X)$ a smaller nonnegative quotient would use a height
$O(X^{\log_2 3-\epsilon})$ for small fixed $\epsilon$. Such a height
is below $X^2$ eventually, so accounts for at most one prime in this
range. Applying (2) with $\sigma$ close enough to $\log_3 2$
gives $O(X^{1-\eta})$ exceptional primes for some $\eta>0$.
Larger $\epsilon$ follow by inclusion. Summing dyadically and using
the elementary lower bound on the number of primes proves (3).

## 3. A moving target test that still leaves more than 94 percent

Use the left block $B$ from the binary word $100$, with $(H,K)=(5,32)$,
a singleton, and a strong one-apex block $W$ in cyclic order.
Equality in (1) gives the actual score
$$
                    L=27K(W)-17H(W).
$$
Let $n=\lceil A\log_2 p\rceil$ for a sufficiently large absolute
constant $A$. Take the $n-2$ internal bits of $W$ independently and
uniformly. Test $L\equiv N\bmod 3N$. In particular the integer
$j=L/N-1$ must be a multiple of six by oddness. Write
$\rho=0.63813001617756565597\ldots$ for the
[universal-content probability](chan-pak-universal-content-density.md).

**PROVED.** As $p$ runs through primes tending to infinity, the test
has probability $(1+o(1))/(3N)$. Conditional on passing, the
probability that $G(W)=1$ tends to
$$
 \begin{array}{c|c}
 N & \text{conditional limit}\\\hline
 p  & 3\rho/2\\
 7p & (3\rho/2)(1-7^{-2})/(1-7^{-3}) .
 \end{array}                                                   \tag{4}
$$
These are about 95.72 and 94.04 percent. Also $G(B)=1$.
Thus polynomial-size heights passing the moving congruence with
universally admissible blocks exist for **every sufficiently large**
target. Yet (3) applies even without testing $G$.

### Proof that the large prime can be conditioned on

Separate the modulus $p$ from the fixed tests modulo three and possibly
seven. For a fixed finite list of other primes use any character of
their full odd profiles. For a moving tail prime $\ell\le n+1$ use
only its first two slots together with the fixed tests at three and
seven. We claim that inserting any nontrivial $p$-character of $L$
into either expectation gives $o(p^{-1}n^{-2})$ uniformly over the
frequencies. Here $p>n+1$ eventually.

Use the proof of the [two-slot Fourier estimate](chan-pak-universal-content-density.md#two-slots-suffice-for-the-moving-tail)
modulo $p$. Recall its independent groups of a left test, a pivot
and a right test with fixed spacers, each of total size $O(\log p)$.
For $L$ the two normalized frequencies before the character multiplier
are $-17,27\cdot2^{n+1}$, the second nonzero modulo $p$.
The proof gives a factor at most $p^{-c}$ per group for an absolute
$c>0$, **even with arbitrary separate unit phases on all test bits
as a set and on all pivot bits as a set**. Indeed the pure test phase
is removed by Cauchy–Schwarz and the pure pivot phases by taking
absolute values after averaging the test bits. The mixed difference
in the binary variables is unchanged.

Take a fixed number $J$ of these groups with $cJ>3$ and $A$ large
enough to fit them. Freeze other sites. Each other prime contributes
only a bounded number of linear summaries per interval for interactions
between tests and pivots. On separated intervals every nonzero base
in the inversion kernel factors as $r^{j-i-1}=r^{-i}r^{j-1}$ for
$i<j$. A zero base contributes nothing. Expand the function of these
summaries in additive characters, leaving separate phases on the two
sets. The absolute coefficient sum is bounded by the number of possible
summary tuples. It is constant for a fixed list and at most
$O_J((n+1)^{O(J)})$ for the extra moving two-slot prime. Thus the
bound is $p^{-cJ}$ times at worst a fixed power of $\log p$, proving
the claim. In particular the size of the fixed list does not enter
the choice of $A$.

Fourier inversion gives $1/p$ times the original probabilities for
the remaining tests plus $o(p^{-1}n^{-2})$ per specified event, for
events specified by linear congruences. At 3, $L=H(W)\bmod3$, so the
one slot is forced nonzero. At 7 the additional condition in the
second lane is one surjective linear equation on three uniform slots,
leaving probability $7^{-2}$ for the zero profile. These statements
and independence on every other fixed list follow from the
[fixed-profile law](chan-pak-independent-questions.md#3-dimension-gives-a-probability-after-fixing-the-sample-space).
The conditional tail beyond $R>7$ is bounded by a constant times
$\sum_{\ell>R}\ell^{-2}+n e^{-c' n}+o(1)$, using the unconditioned
two-slot estimate above for $\ell\le n+1$ and summing the extra
Fourier errors. Larger primes cannot divide $G(W)$. This gives (4).

## Reproduction and scope

**FINITE-EXACT.** The [checker](../04-computation/experiments/chan_pak_intact_block_quotient.py)
uses all subsets in all labelled strong quotients through order five,
a transitive hostile control, and direct subset counts on thirty cyclic
enclosures. For every strong endpoint word of length 16 it also tests
the moving congruences at $p=23,61,101$. At 23 the two lanes have
235 and 36 hits, of which 221 and 36 have $G(W)=1$. No exact hit
occurs at that particular length.

    python3 -B 04-computation/experiments/chan_pak_intact_block_quotient.py

**OPEN.** This obstruction uses intact homogeneous blocks, the specified
internal alphabet and a small quotient. The [prescribed partner join](chan-pak-prescribed-partner-density.md)
changes a root edge across the two sides. Both its measurable success
and its remaining slope restriction concern a different family.
