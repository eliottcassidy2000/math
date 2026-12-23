# A prime answer has no two independent questions

**PROVED.** Give the $N>1$ possible answers equal probability. Then
$N$ is prime exactly when every two nonconstant binary questions are
dependent. This is an elementary characterization. Independence would
require
$$
 N |A\cap B|=|A|\,|B|
$$
for two proper nonempty events. A prime cannot divide that product.
If $N=ab$ with $a,b>1$, put the outcomes in an $a\times b$ rectangle
and ask about the first row and first column.

There can be exponentially more **distinct** questions than outcomes.
Mutually independent nonconstant questions are much scarcer. Their
joint support has at least $2^k$ cells for $k$ questions. The distinction
matters in [Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17),
where the outcomes here are the individual ordered Hamilton paths of
one tournament. A different experiment samples the tournament itself.

## Independence with one question already specified

For an observable $X$ on a finite uniform space let
$$
               g_X=\gcd_x |X^{-1}(x)|
$$
using just attained values. The maximum entropy in nats of any
question independent of $X$ equals $\log g_X$. In fact every probability
of the independent answer must be an integer multiple of $1/g_X$.
Its denominator divides every fibre size. Conversely, assign equal
multiplicities to each of $g_X$ answers separately within every fibre.
This realizes the uniform maximum and every coarsening. In particular
the number of possible equiprobable answers can be any divisor of $g_X$.

An equivalent structural definition of a prime is that **every
nonconstant partition** of its uniform space leaves zero entropy
available to an independent question. For an $N$-cycle the Chinese
remainder projections alone test distinct prime factors. They could
miss $p^a$ at a single place, where the low digit and the remaining
digits are independent for $a>1$.

### An intrinsic exterior question

Fix a proper nonempty homogeneous block $B$ of a tournament $T$.
Outside it write $O$ for the vertices beaten by the block and $I$
for the vertices beating it. Let $\nu$ be the maximum matching size
of arcs from $O$ to $I$. For a uniform Hamilton path keep

* the ordered exterior prefix and suffix before and after the block,
* the **unordered collection** of directed exterior excursions between
  consecutive visits to the block, each with its vertex order retained.

Erase the contents of the block visits. Let $f_j(B)$ count ordered covers
of $B$ by $j$ nonempty paths. Then the exact independent entropy is
$$
 \boxed{\log G_J(B),\quad G_J(B)=\gcd_{1\le j\le J}(j-1)! f_j(B),
             \qquad J=\min(|B|,1+\nu).}                         \tag{1}
$$
A fibre with $j$ visits has $(j-1)! f_j$ elements. Each excursion
starts in $O$ and ends in $I$. Their disjointness produces $j-1$
matched arcs. Conversely take any $j-1$ matched pairs as excursions
between $j$ block placeholders. Insert remaining exterior vertices
one at a time into this path. A new vertex is comparable with each
entry, so one can prepend, append or insert at a transition from
in-neighbor to out-neighbor. The placeholders stay separated.
Expand them by any ordered $j$-cover, which exists by splitting a
spanning path of $B$. This gives exactly the asserted range of $j$.

The [matching bandwidth argument](../session197/path-polynomials/CONSEQUENCES.md)
and the [universal module content](../session197/path-polynomials/UNIVERSAL_MODULE_CONTENT.md)
are inherited. Here the matching is fixed by the actual exterior and
we ask for the largest independent alphabet **on those very paths**.
Restoring the relative order of the excursions would remove the
factorial from the fibre size.

### Backwards constraints on the two outstanding families

For a strong host the contracted block lies on a directed triangle.
Indeed both sides are present and there must be an arc from $O$ to $I$.
The induced directed triangle with $B$ substituted has $H(B)+P_B(2)$
paths by splitting at the two exterior vertices. Here $P_B(2)$ counts
ordered two-slot covers allowing empty slots. Inserting the remaining
vertices by a deterministic insertion rule is injective since deletion
recovers the path. Hence
$$
      H(T)\ \ge\ H(B)+P_B(2)\ \ge\ (|B|+2)H(B),                \tag{2}
$$
the last step using every cut of every path of $B$.

For a prime answer $G_J=1$ since $G_J\mid H(B)<H(T)$ and
$G_J\mid H(T)$. For $H(T)=7p$ with $p\ge23$ prime, **$G_J$ divides
7**. If $p\mid G_J$, (2) implies $|B|\le5$, where the maximum path
count is 15 by direct enumeration. This addresses the
[prime and septuple reduction](../05-knowledge/results/chanpak_prime_atoms_paired_septuples_20261202/README.md).
For every prime $p\ge23$ these necessary tests apply to every proper
block of a strong realization. They imply neither existence nor
primality. The five-vertex tournament with outmasks $(10,28,25,16,1)$
is rigid with no nontrivial proper block and has nine paths.

For an odd prime $\ell$ dividing $H(B)$, let $e$ be the first
$t\ge1$ with $P_B(t)\ne0\bmod\ell$, or infinity if none. The
[slot polynomial and parity argument](chan-pak-independent-questions.md#1-which-numbers-must-a-block-remember)
shows one need only test through $(\ell-1)/2$. For finite $e$ the
fewest exterior vertices capable of removing $\ell$ from the answer
is **exactly $2(e-1)$**. The triangular binomial change gives a
first nonzero $f_e=P_B(e)\bmod\ell$, and $e\le |B|$. Formula (1)
gives the lower bound. At exactly that size the residue is
$$
             \mu(e-1)!\,P_B(e)\pmod\ell,
$$
where $\mu$ counts perfect matchings from $O$ to $I$. Indeed maximal
excursions must each use two vertices and consume the entire exterior.
Put the exterior in transitive order $O_1,I_1,\ldots,O_{e-1},I_{e-1}$.
The only perfect matching is the diagonal one. This host is strong
and attains the bound. For $e=\infty$ no exterior suffices.

## Six vertices and three prime answers

**FINITE-EXACT.** Use outmasks $(44,53,56,50,33,0)$ numbered from
bit zero. Its first three $f_j$ are $13,182,828$, so $G_2=13$ and
$G_3=1$. A single directed triangle around it gives $221=13\cdot17$.
With four outside sites consider all $16\cdot64=1024$ choices of
incidences with the block and orientations on the exterior. Exactly
168 have a perfect matching. All those hosts are strong.

| Count | Labelled choices | Prime |
|---:|---:|:---:|
|3593|24|yes|
|3645|24|no|
|3853|24|yes|
|4009|48|no|
|4217|24|yes|
|6549|24|no|

The first five counts are 5 modulo 13 and the last is 10, according
to whether there are one or two matchings. With fewer than two
matched pairs a strong host has count divisible by 13 and larger
than 13. Without strength the old count 13 itself can survive by
adding a transitive flank. Thus the three prime answers in the table
are exhaustive for strong hosts with this block and four exterior sites.

### Many inequivalent questions, one answer

Write $F$ for the five-vertex tournament $(12,21,24,18,1)$.
Use an ordered sum of $a$ copies of $F$ and $b$ singleton vertices
as the inner block, allowing all shuffles. The four exterior sites
are in the alternating order above. They give the quotient
$(10,28,25,16,1)$, the same nine-path example used earlier.
There are 9, 10 and 2 ordered exterior arrangements with one, two
and three visits. Thus the actual count is
$$
       9 f_1+10 f_2+2 f_3
       = 2\cdot471^a 3^b+4\cdot104^a 2^b-5\cdot13^a .
$$
Here $P_F(1),P_F(2),P_F(3)=13,104,471$ and each slot multiplies
under ordered joins.

For $a\ge1$ the $\binom{a+b}a$ resulting strong tournaments are
pairwise nonisomorphic and rigid. The large block is intrinsic.
A module meeting multiple quotient parts projects to a quotient
module, hence must meet all five parts by the finite quotient test.
If it misses any member of the large block, that member sees the
four exterior vertices in both directions, a contradiction.
Thus the large block is the unique maximal nonsingleton proper
module. Both the quotient and $F$ are rigid by finite checks.
The strong components of the inner block give its ordered shuffle
back, since $F$ is strong. In particular at $(a,b)=(3,5)$ there
are **56** such rigid tournaments of order 24 sharing the prime
answer **50,924,707,553**. The formula gives exponential multiplicity
at balanced shuffles, with no claim of primality there in general.

## Relation to the two supplied notes

[Foundation-0's definition](https://github.com/Foundation-0/definition/blob/main/DEFINITION.md)
separates an aggregate of local indices from a height budget.
Its [root-isolation trace](https://github.com/Foundation-0/definition/blob/main/ROOT_ISOLATION.md)
distinguishes cited calls of the model existence statement from
imports and distinguishes the two applications. Here the finite
analogue is elementary. The available independent entropy is
$\log G_J=\sum_\ell v_\ell(G_J)\log\ell$. A larger matching can
only decrease it. If the matching increases by one, the exact loss
at each prime is the excess of the old minimum valuation over the
new term, truncated below at zero. This is a statement about a
fixed finite uniform space and its possible exterior questions across
hosts. It invokes no number-field existence theorem or upstream
conjectural conclusion. Existence of an adelic model does not itself
supply a tournament with a requested count.

**OPEN.** In the [inverse construction](chan-pak-independent-questions.md)
we can attain all permitted congruences in a single strong host, and
control the relative real error. Uniform control of the last nonzero
integer discrepancy remains missing.

### Exact replay

    python3 -B 04-computation/experiments/chan_pak_exterior_questions.py

The [checker](../04-computation/experiments/chan_pak_exterior_questions.py)
uses subset path DP on all exterior choices, explicitly groups individual
paths on the two-versus-two split and the transitive controls, and checks
the small quotient, prime answers and shuffles. No counts here identify
isomorphism classes by their path count.
