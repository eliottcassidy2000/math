# Even and odd tournament orders: what a count bucket must remember

**PROVED:** a labelled odd-panel decoder, its smallest even-order histogram
obstruction, a cyclic-triple arrangement quotient using a published theorem,
an exact vertical neutral edit graph, and parity-split converse bucket
series. **FINITE-EXACT:** the order-six histogram ambiguity and the
all-order self-converse parity spectrum through height 123. These results
do not establish Chan–Pak cofiniteness.

Here \(H(T)\) is the number of directed Hamilton paths, always odd;
**even/odd means the number of vertices**, unless another parity is explicitly
named. Use two metagraphs separately. The edit graph has arc flips and induced
one-vertex changes. The pinned-path complement graph has blue and black
lines and folds converse classes; a line can reverse many arcs at once.
Its known sheets, voltages and scalar node masses are inherited from the
[natural bucket atlas](metagraph_natural_bucket_atlas_even_odd_20261208.md),
not identified with the edit graph's edges.

## 1. The odd panel determines the even panel, but keep the arrangement

Fix the labelled vertex set \(V\), write \(H_U=H(T[U])\), \(H_\varnothing=1\),
and use the commutative square-free ring
\(\mathbb Q[x_v:v\in V]/(x_v^2:v\in V)\).
The [Grinberg–Stanley odd-cycle formula](https://arxiv.org/abs/2307.05569)
is equivalently
\[
F(x)=\sum_{U\subseteq V}H_Ux_U
=\exp\left(\sum_{v\in V}x_v+
 2\sum_{\substack{W\subseteq V\\|W|\ge3\ \mathrm{odd}}}
        c(W)x_W\right),
\]
where \(c(W)\) counts spanning directed cycles in \(T[W]\) modulo rotation.
Expanding the exponential partitions the sites into singleton atoms and
odd-cycle supports. It follows that \(F(x)F(-x)=1\). This is the subset-indexed
algebra behind the signed two-path split used in [the overlapping rail
construction](chanpak_overlapping_moore_cycle_rails_20261209.md) and the
terminal-transfer involution of
[THM-4184](../../01-canon/theorems/THM-4184-path-cover-parity-ordinal-cocycle-and-lollipop-positivity.md).

Write \(F=E+O\) by degree parity. Then \(E^2-O^2=1\) and \(E\) has constant
term one, so \(E=\sqrt{1+O^2}\). In particular, for nonempty even \(V\),
\[
H_V=\sum_{k\ge1}\gamma_k
       \sum_{\substack{\pi\text{ partition of }V\\
                 \#\pi=2k,\ |B|\text{ odd for all }B\in\pi}}
           \prod_{B\in\pi} H_B,\quad
\gamma_k=(2k)!\binom{1/2}{k}
 =(-1)^{k-1}(2k-1)!!(2k-3)!!.
\]
Here \((-1)!!=1\). No even-sized proper counts, nor actual
orientations, are needed in **this decoder**. Conversely \(O\) is not
determined by \(E\) at arbitrary order: on three sites the cyclic and
transitive tournaments have identical proper even data and different
whole counts. More generally the only top odd atom in the logarithm
is \(2c(V)\), and the proper odd panel supplies all lower atoms.
This is a different observable from the [full isoclass deletion-deck
theorem, THM-4863](../../01-canon/theorems/THM-4863-path-weighted-deletion-tower-merged-deck-parity-law-and-deck-determines-hamiltonian-path-count-up-to-hamiltonian-cycles.md):
the panel here uses just numbers but keeps their subset labels.
At odd \(n\ge5\) it can even recover the top atom through the triangle
arrangement below, an option a full *unlabelled* deck does not automatically
provide.

There is also a cheap aggregate test. A collection omitted by a
vertex deletion contributes to \(H_V-H_{V-v}\) iff a unique cycle
of that collection contains \(v\), so
\(H_V-H_{V-v}=2\sum_{C\ni v}H_{V-C}\) over directed odd cycles.
Modulo 4 only single cycles count, and each has odd size. Thus
\[
\sum_v H_{V-v}\equiv (n-1)H_V+1\pmod4 .
\]
For even \(n\), the multiset of opposite-parity vertex-deletion
counts therefore determines \(H\bmod4\). For odd \(n\) its sum
modulo 4 is just \(n\bmod4\), independent of \(H_V\bmod4\).

### The first even-order histogram collision: 29 versus 33

At order four the actual formula is \(H_V=\sum_vH_{V-v}-3\), so
the sorted odd rows suffice. At order six let \(t\) be the number of
directed triangles and \(p\) the number of *complementary pairs* of
directed triangles. The decoder specializes to
\[
H_V=\sum_v H_{V-v}-5-4t+4p.
\]
The \(3+3\) products retain \(p\); the \(1+5\), \(1+1+1+3\),
and \(1^6\) terms only need the separate histograms. Thus a matched
pair counter is all that an order-six scalar histogram needs to add.

There are two concrete labelled tournaments with outgoing row masks
\((28,45,56,48,34,1)\) and \((10,44,57,48,35,1)\), where bit \(v\)
means an arc to \(v\). Each has six cyclic triangles and deletion
counts \(5,5,9,9,13,13\); all singleton counts equal one. The first has
two complementary triangle pairs and \(H=33\); the second has one
pair and \(H=29\). This difference is invisible to **all** their
sorted proper odd-count layers, not to the fully labelled layers.
It also shows the universal aggregate mod-4 result cannot be
strengthened to mod 8 even when all the lower odd histograms are present.

**FINITE-EXACT:** among the \(2^{15}=32768\) labelled tournaments at
order six there are 31 distinct buckets given by \((t,\operatorname{sort}(H_{V-v}))\),
only one of which branches in \(H\): this one. It splits by \(p=1,2\),
so one extra bit *only in that bucket* is sufficient and necessary for
a scalar-height decoder at order six. This binary result is not a
proposed all-order two-state rule.

### A three-site arrangement really is enough for all induced counts

The exact indexed three-site panel \(H_{\{a,b,c\}}\in\{1,3\}\)
is equivalent to the hypergraph of cyclic triples. By
[Boussaïri–Ille–Lopez–Thomassé, Theorem 2](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf),
two tournaments on the same sites with the same cyclic triples
differ by a sequence of reversals *inside modules*, where a module
has uniform comparison with every exterior vertex. A module reverses
every maximal run of its vertices in a Hamilton path and leaves
the intervening exterior words alone. This is a bijection: boundary
arcs remain legal because the module was seen uniformly from outside,
and the reversal inside a run matches the changed arcs. The argument
works on every induced subset by intersecting the module with that
subset, and for directed cycles by doing the same in cyclic order
(reversing the entire cycle if it lies wholly inside the module).

Consequently cyclic-triple incidence, module-reversal class, and
the full indexed \(H_U\) array are **the same equivalence relation**
on labelled tournaments. They do not determine the pinned tiling
or all individual edit ports. Indeed the triple panel has no absolute
order in a transitive tournament. More generally its hypergraph
components are the SCC supports: a connected union of cyclic triples
is strong, and an outside vertex sees every triple uniformly unless
it closes a crossing cyclic triple. Uniformity propagates across
overlapping triples; between components it yields an acyclic
tournament quotient (otherwise there is a crossing triangle).
Thus this panel keeps the strong supports but forgets their
linear arrangement. The latter has its own small register below.

## 2. Neutral edits: the parity layers are two slices of a product

**Deletion equality.** \(H(T)=H(T-v)\) iff \(v\) is a singleton
strong component. This follows from the exact odd-cycle deletion
gain above and the SCC support test. Therefore every count-preserving
one-vertex move adds or removes a singleton SCC, not a vertex of
a strong core. Such moves toggle order parity.

Write an ordinary unlabelled class as its uniquely ordered nontrivial
strong word \((C_1,\ldots,C_k)\), together with a vector
\(p=(p_0,\ldots,p_k)\) of lengths of the intervening transitive
singleton runs. At fixed count \(q\), let \(\mathcal N_i\) denote
a connected component of the unlabelled neutral single-arc graph
on strong classes of order \(|C_i|\) and count \(H(C_i)\).
Using the [fixed-order neutral factorization](changing_core_returns_20261113/geometry/NEUTRAL_SCC.md)
and the new vertical equality condition, the connected component
under *all* neutral single-arc and one-vertex edits is exactly
\[
 \mathcal N_1\square\cdots\square\mathcal N_k
   \ \square\ \mathbb Z_{\ge0}^{\,k+1},
\]
with unit coordinate edges in the last factor. For \(q=1\)
omit the empty tournament vertex if only nonempty orders are wanted.
The reason no neutral route leaves this product is that a cross-SCC
flip is strictly increasing except for swapping consecutive
singleton labels, which is trivial on unlabelled classes. An
internal flip splitting a strong block would increase on undoing,
so is not neutral; any genuine neutral inner flip keeps its block.
Every unit gap edit lifts and every internal edit of a factor lifts.
The converse quotient reverses the core word with all factors
conversed and reverses the gap vector. These are claims for the
edit graph; the complement-line metagraph has its separate voltage
and multiplicity rules.

On level \(n\) with active order \(m=\sum|C_i|\) the padding vector
is a weak composition of \(n-m\), giving exactly
\(\binom{n-m+k}{k}\) placements for this core word. The odd and
even layers have the same inner graph on each of their padding
slices, but different birth orders and different available
compositions. If retaining a single parity, contract consecutive
pairs of vertical unit edits to 2-step edges. That permits
\(p\mapsto p+2e_j\) and legal trades \(p\mapsto p-e_i+e_j\);
the slice of each connected component on either parity alone
is again connected with these edges (trade any lone remaining
singleton to one marked gap and remove the other singletons in
pairs). This describes how to organize the rows, not just how
many entries each row has. At each fixed \(n\) the neutral blocks
are more refined than the scalar height bucket.

## 3. The converse-folded parity buckets

Let \(S_d(z)\) count unlabelled nontrivial strong classes of
height \(d\) by order, and \(S_d^*(z)\) count the self-converse ones.
The ordered SCC results in [the first-birth atlas](chanpak_birth_atlas_metagraph_20261117/factor/PROOF.md)
and [the converse spectrum](../../session197/orbit-wildcard/CONVERSE_SPECTRUM.md)
give the inputs. The all-order series with padding and the actual
parity split are as follows.

Let \(A_q(z,u)\) count all unlabelled classes of height \(q\)
by order and the number of nontrivial strong factors, allowing
the empty class for \(q=1\). A word of \(k\) strong factors
contributes \(u^k z^{m}/(1-z)^{k+1}\). Equivalently,
\[
 A_1(z,u)=(1-z)^{-1},\qquad
 A_q(z,u)=\frac{u}{1-z}\sum_{d>1,\ d\mid q}S_d(z)A_{q/d}(z,u)\quad(q>1).
\]
Define \(B_{q,\epsilon}(t,u)\) for the self-converse classes of
order \(2j+\epsilon\), with \(t^j\) and the same \(u\) grading;
let \(S^*_{g,\epsilon}(t)\) be the corresponding strong series.
Then the exact parity rows are
\[
 B_{q,\epsilon}(t,u)=
 [q\text{ square}]A_{\sqrt q}(t,u^2)
 +\sum_{\substack{d^2g=q\\g>1}}u\,S^*_{g,\epsilon}(t)A_d(t,u^2).
\]
A palindromic SCC word is uniquely left half, center, and reflected
converse right half. The halves contribute even total order and
square height. For trivial center the even row uses no center
and the odd row uses exactly one singleton. For nontrivial center
its parity selects the row forever, regardless of paired padding.
In particular, nonsquare targets can occur on just one parity
even with arbitrary allowed padding. The odd bucket size of a
self-converse node in the old format is \(H/|\mathrm{Aut}|\); a
paired node has twice that many pinned tilings. Those are not
the order parities. Within a fixed core word
\(|\mathrm{Aut}|=\prod |\mathrm{Aut}(C_i)|\) is independent of
its padding, so exactly the same degree arguments below apply
to tiling-weighted rather than class-weighted shelves.

For attained \(q>1\), let \(\kappa(q)\) be the largest number
of nontrivial strong factors in an ordered decomposition of
\(q\). It is finite, at most the number of prime factors with
multiplicity. The entire ordinary bucket has eventual polynomial
degree \(\kappa(q)\) in \(n\), with positive leading coefficient
on either parity. Every converse-fixed bucket on either parity
has degree at most \(\lfloor\kappa(q)/2\rfloor\) (or is empty);
more precisely its degree is the largest \(\kappa(d)\) among
the half heights in the displayed formula with a nonzero term,
taking \(\kappa(1)=0\). Positivity prevents leading cancellations.
So on either parity, for any *fixed* attained \(q>1\), the
fraction of ordinary classes that do not pair under converse
is \(O_q(n^{-\lceil\kappa(q)/2\rceil})\). Likewise for pinned
tiling mass. This fixed-height dilution is separate from the
[all-height mass asymptotic](chanpak_tiling_viewpoint_20261123/MASS.md).
For \(q=3^a5^b\), each maximum-length word uses just the unique
strong triangle and unique strong four-vertex height-5 class;
\(\kappa=a+b\) and the ordinary bucket's leading coefficient is
\(1/(a!b!)\). It is the ordered-word analogue of the
[sharp size bounds for the same heights](chanpak_overlapping_moore_cycle_rails_20261209.md).

### Exact finite spectrum through 123, over all orders

Apply [Busch's bound](https://doi.org/10.37236/1141)
\(5^{n-1}\le H^3\) to each strong central block. Since
\(5^9>123^3\), only strong cores through order nine are needed.
Enumerate self-converse cores by fixing a symmetric directed
Hamilton word and assigning one bit to each off-spine reflection
orbit. This is complete by the
[anti-involution normalization theorem](../../session197/orbit-wildcard/CONVERSE_MASS.md):
an anti-involution acts on Hamilton paths by reflection and
reversal, and their odd number forces a fixed path. The finite
number of acceptable normalized presentations, not distinct
classes, at \(n=3,\ldots,9\) for strong \(H\le123\) was
\(1,3,14,59,236,125,83\). Allowed left heights up to
\(\lfloor\sqrt{123}\rfloor\) are \(1,3,5,9,11\);
height 7 is absent by the inherited
[order spectrum](../../session207/size-spectrum/PROOF.md).

The resulting **unrestricted-order self-converse** buckets are:

| Order parity possible | Heights |
| --- | --- |
| even only | 5, 17, 29, 37, 57, 73, 89 |
| odd only | 3, 11, 13, 15, 27, 31, 51, 61, 67, 69, 71, 75, 77, 79, 83, 87, 91, 93, 95, 97, 99, 111, 115, 123 |
| both | 1, 9, 25, 33, 41, 45, 49, 65, 81, 85, 105, 117, 121 |

Every other height through 123 is absent from the self-converse
spectrum, not necessarily from the ordinary spectrum. For example
ordinary graphs of height 29 have witnesses on both parities
by padding, while their self-converse witnesses are even only.
Height 15 is odd only in the self-converse bucket, although ordinary
strong witnesses exist at orders five and six. There are strong
self-converse witnesses of height 33 on both parities (orders six
and seven). A symmetric square-height construction may supply
a parity missed by all its strong cores: height 81 has only odd
strong self-converse cores through the rigorous cap, but both
parities as a paired ordinal word. These cases distinguish a
primitive parity obstruction from a projection artifact.

## 4. Replay for both finite receipts

The Python 3 program below uses only mask orientations and the
standard subset/last-vertex recurrence. For the small examples
a mask on pair \((u,v)\), \(u<v\), has bit 1 for \(v\to u\);
a self-converse mask is instead indexed by the successive
reflection orbits produced by the loop. Reproduction is independent
of any isomorphism classifier. Run as a Python 3 script; the
order-nine panel is the slow part (a few hundred million simple
subset operations in a straightforward interpreter).

~~~python
from collections import defaultdict
from itertools import combinations

def boards(n, symmetric=False):
    pairs = list(combinations(range(n), 2))
    if not symmetric:
        base = [0]*n
        orbits = [(e,) for e in pairs]
    else:
        base = [1<<(i+1) if i+1<n else 0 for i in range(n)]
        orbits = []
        for u,v in pairs:
            if v == u+1: continue
            r = n-1-v,n-1-u
            if (u,v) <= r:
                orbits.append(((u,v),) if (u,v)==r else ((u,v),r))
    for w in range(1<<len(orbits)):
        a = base[:]
        for j,orb in enumerate(orbits):
            for u,v in orb:
                if w>>j&1: a[v] |= 1<<u
                else: a[u] |= 1<<v
        yield a

def reach(a, i):
    s = 1<<i
    while True:
        t = s
        for j,a_j in enumerate(a):
            if s>>j&1: t |= a_j
        if t == s: return s
        s = t

def hp(a):
    n = len(a)
    m = 1<<n
    dp = [[0]*n for _ in range(m)]
    for v in range(n): dp[1<<v][v] = 1
    for s in range(1,m):
        for v,c in enumerate(dp[s]):
            if not c: continue
            g = a[v] & ~s
            while g:
                b = g & -g; g -= b
                dp[s|b][b.bit_length()-1] += c
    return [1]+[sum(row) for row in dp[1:]]

D = defaultdict(set)
for a in boards(6):
    h = hp(a)
    t = sum(h[s]==3 for s in range(64) if s.bit_count()==3)
    key = t,tuple(sorted(h[63^(1<<v)] for v in range(6)))
    p = sum(h[s]==h[63^s]==3 for s in range(32) if s.bit_count()==3)
    assert h[63] == sum(key[1])-5-4*t+4*p
    D[key].add(p)
assert len(D)==31
assert {k:v for k,v in D.items() if len(v)>1}=={
    (6,(5,5,9,9,13,13)):{1,2}}

ds = [1,3,5,9,11]
rows = [{d*d for d in ds} for _ in range(2)]
strong = [set(),set()]
hits = []
for n in range(3,10):
    c = 0
    for a in boards(n,True):
        # The fixed forward spine means only the last vertex's reach is needed.
        if reach(a,n-1) != (1<<n)-1: continue
        h = hp(a)[-1]
        if h>123: continue
        c += 1
        strong[n%2].add(h)
        rows[n%2].update(d*d*h for d in ds if d*d*h<=123)
    hits.append(c)
assert hits==[1,3,14,59,236,125,83]
for x in (rows[0]-rows[1], rows[1]-rows[0], rows[0]&rows[1]):
    print(sorted(x))
~~~

**Next structural comparison.** For arbitrary even order the exact
invisible information in sorted odd rows is the complementary
partition sums, not generic line voltages: those sums contract actual
disjoint labelled sets. One can store their contribution only in
ambiguous scalar buckets, as with the single order-six bit. At
scales beyond six, factor out neutral padding first; then compare
the smallest relation needed to compute the odd-set partitions
with full cyclic-triple incidence on each active core. This
separates reconstruction of the height from reconstruction of
the tournament or its editable ports.
