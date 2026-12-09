# Gluing odd cycles at one vertex, then controlling the mixed cycles

**PROVED:** an exact transfer for tournaments built from a reverse rail and
arbitrary ordered interior tournaments; an independent switch law; sharp
strong and active order bounds for the indicated families; and two
power-saving counting bounds for transitive-interior subclasses.
**FINITE-EXACT:** a bounded mixed-interior catalogue and four direct path
counts. **OPEN:** unrestricted Chan–Pak, including cofiniteness.

The question is Conjecture 6.2 of [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf):
which odd numbers are actual directed Hamilton-path counts \(H\)? Here a
Moore cycle is an undirected degree-two odd cycle, then oriented cyclically
as a constraint inside a complete graph. It is not an induced cycle in the
completed tournament, and the number of marked cycles is not the number
of Hamilton paths.

## 1. Three distinct meanings of “\(q\) copies at size \(s\)”

* Edge-disjoint prescribed cyclic permutations on the same \(s\) sites
  require \(q\le\lfloor(s-1)/2\rfloor\). For odd \(s\), [Walecki's decomposition](https://londmathsoc.onlinelibrary.wiley.com/doi/abs/10.1112/plms.12480)
  permits every such \(q\) simultaneously. The constrained arc count is
  \(qs\), leaving \(\binom{s}{2}-qs\) free orientations. Cutting one seam
  per cycle leaves \(q(s-1)\) constrained arcs, but \(q\) paths planted
  does not imply \(H=q\). Flipping a seam instead of leaving it free
  makes that seam compulsory again, with its opposite direction. In
  particular **the full list** of Hamilton paths cannot be pairwise
  arc-disjoint when \(H>1\). At \(s\le4\), the packing bound
  \(\lfloor s/2\rfloor<3\) and Rédei parity suffice. At \(s\ge5\), use
  the [local relocation theorem](../chanpak_rooted_tiling_transfer_20261124/README.md):
  two paths linked by one vertex relocation share at least \(s-4\)
  original arcs, because at most three original arcs disappear. The
  path relocation graph is connected. Likewise if prime \(H=q>3\),
  not all paths can be obtained by cutting spanning directed cycles:
  those closed paths occur in batches of \(s\), so \(s=q\) would
  contradict the [Busch strong-order bound](https://doi.org/10.37236/1141).
* Vertex-disjoint copies of a prescribed directed \(s\)-cycle have
  minimum possible completion count \(\mu_s^q\), where \(\mu_s\) is the
  minimum \(H\) of a strong \(s\)-tournament. Each copy makes its
  \(s\)-vertex restriction strong. The [odd-cycle collection formula](https://arxiv.org/abs/2307.05569)
  permits independent collections inside the disjoint copies, hence
  gives the bound. Conversely, by Camion's theorem relabel a minimizing
  tournament along one of its spanning directed cycles, and join \(q\)
  such blocks in order. At the minimum and on these sites alone, the
  [factor-gap theorem](../chanpak_midpoint61_latin_20261125/FACTOR-GAP.md)
  forces a transitive quotient with uniform cross edges. Thus if \(c_s\)
  is the number of labelled minimum completions of one prescribed cycle,
  there are exactly \(q!\,c_s^q\) minimum completions on the fixed sites.
  This is the count of legitimate choices, not the raw power of two
  suggested by counting unconstrained edges.
* Copies **sharing one endpoint with their neighbor** can still multiply
  their full path counts. A row of \(k\) transitive interiors of size
  \(s-2\) has \(k(s-1)+1\) sites and count
  \((1+2^{s-2})^k\), saving exactly \(k-1\) sites over using the same
  end-chord cells as disjoint components. The mixed odd cycles restore
  precisely the terms lost when the old cycles become incompatible.
  The proof below quantifies the restoration and works for arbitrary
  interior tournaments. The all-triangle and all-four-vertex cases
  reproduce the classical extremal-rate constructions, not a new
  claim of priority for those examples.

## 2. The two readings of a port

Let \(x_0,\ldots,x_k\) be a rail, with a tournament \(M_i\) between
\(x_{i-1}\) and \(x_i\). All edges between the successive pieces
\(x_0,M_1,x_1,\ldots,M_k,x_k\) are forward except the marked edges
\(x_i\to x_{i-1}\). A middle may be empty. Its two readings are
\[
h_i=H(M_i),\qquad A_i=\sum_{S\subseteq M_i} H(M_i[S])\,H(M_i\setminus S).
\]
The empty tournament has \(H=1\). Here \(A_i\) counts covers by two
ordered paths, either allowed to be empty. Define \(B_i\) by inserting
\((-1)^{|S|}\) into the same sum. The pair \(h,A\) is the entire
nonempty-interface data; the third reading \(B\) is exactly the flag
\([M=\varnothing]\). Indeed, expand both \(H\)'s by the
Grinberg–Stanley odd-cycle collection formula. For any fixed collection,
each cycle goes as a unit into one path's vertex set or the other's;
uncovered singletons may likewise go on either side. In the signed sum
every unit has odd size and gives cancellation, except when the whole
tournament is empty. In the unsigned sum, a collection of \(c\) cycles
on \(d\) vertices has weight \(4^c2^{|M|-d}\), since its cycles also had
weight \(2^c\) before coloring. In particular \(A\ge2^{|M|}\), and
\(A\ge2h\) for nonempty \(M\) by the two empty-path splits. Transitive
nonempty interiors have \((h,A)=(1,2^{|M|})\).

A directed simple cycle not within an interior must use a consecutive
run of return edges \(x_j\to\cdots\to x_{i-1}\). Each cut between its
extreme rail positions has just one backward edge, which must be used,
and the run's vertices already occur consecutively in the cycle. The
remaining forward path visits increasing interiors within the run,
using a possibly empty internal directed path in each. The unused
vertices in that interior support their own odd-cycle collections.
All surviving return runs in a vertex-disjoint collection are
non-touching on the rail, so there must be at least one intervening
unused edge between distinct runs. The exception that a one-edge
return cannot close immediately by using the same edge backward does
not affect the count: the putative circuit has length two and its
unsigned and signed contributions cancel.

The odd-cycle contribution of one run is therefore
\[
\prod_{\ell=i}^j A_\ell-(-1)^{j-i+2}\prod_{\ell=i}^j B_\ell.
\]
It is already weighted by two for the new odd cycle. The sign is
the parity of the number of rail vertices visited, before accounting
for the internal choices. Keep \(Z=H\) of the prefix, \(P=h_{\rm last}\)
times \(H\) of the preceding prefix, and \(S\) the signed run sum
for runs ending at the last return (including all earlier compatible
collections). Initialize \((Z,P,S)=(1,1,0)\). Appending one marked
return and its middle sends
\[
S'=B(P-S),\qquad P'=hZ,\qquad
Z'=hZ+A(Z+S)-S'.                                    \tag{1}
\]
To see the compression: if \(U\) is the corresponding unsigned
run sum, then \(U'=A(P+U)\) and \(Z=P+U-S\), so \(U\) need
not be carried. In the signed recurrence the run of length one
has positive rail sign and extending an old run reverses its sign.
The zero-length prefix uses \(U=S=0\). The recurrence stays in
\(0\le S\le P\le Z\), and \(Z'\ge Z\): for an empty interior
\(Z'=2Z+2S-P\); for a nonempty one \(Z'\ge(h+A)Z\).

### Physical switch law

Reverse any chosen subset of the return edges to forward. The active
runs separate at the inactive returns; the interior of an inactive
cell contributes \(h_i\). Equivalently the inactive cell transfer is
\((Z,P,S)\mapsto(hZ,hZ,0)\): there is no run ending at it, and the fresh
rail vertex is an ordinal boundary. If all middles are nonempty and
\(I\) is the set of returns kept backward, the result is exactly
\[
H=\prod_{i\in I}(h_i+A_i)\prod_{i\notin I}h_i .
\]
The orientations of **every other edge** stay fixed, including all
internal arcs and all inter-cell chords. This is a real independent set
of edge switches, albeit multiplicative, not additive. Keeping only
the inner path count fails even at fixed inner size: on five vertices
with row-major unordered pair bits (0 forward, bit 1 backward),
masks 40 and 76 both have \(H=15\), but \(h+A=123,135\). Their \(A\)
readings distinguish the same one-return test without preserving all
of their arcs.

### The empty seam recovers the mixed terms

Put one empty middle between any two nonempty interiors; write
\(F_i=h_i+A_i\). With its return on versus off the pair of counts is
\[
F_1F_2,\qquad 2F_1F_2-h_1h_2 .
\]
The end products and the subtraction come from (1), not from
cutting marked cycles one at a time and ignoring the new cycles.
For transitive middles of sizes \(a,b\) the second output is
\(2(1+2^a)(1+2^b)-1\); e.g. \((a,b)=(1,2)\) gives 29 on seven
sites. Two empty seams with unit middles give 31 on seven sites.
This overlaps the [old selected ternary grammar](../chanpak_midpoint61_latin_20261125/TERNARY.md)
in its local building blocks, but does not pay for the missing
compatibilities by assuming a completion has no extra cycles.
For the \([1,0,3,0,1]\) transitive rail the actual count is 313
on 11 sites; the earlier strong CRT note attained 313 by a different
chart. The all-empty rail has the known Tribonacci recurrence:
on its original linear order reverse only consecutive edges.
Equation (1) extends that corner to weighted, nontransitive interiors.
The least-used ingredient here is the signed two-path split, not a
new fit to a known ternary series.


### Moving a seam instead of growing it gives exact neighbors

Use five cells with middles \(1,0,M,0,2\), the first and last
transitive, and keep all three nonempty-cell returns on. Let the
two empty returns be independently switchable on the **same**
labelled host. Write \(h=H(M),F=h+A(M)\) with \(M\ne\varnothing\).
The complete square of counts is
\[
\begin{array}{c|cc}
 &\text{right off}&\text{right on}\\\hline
\text{left off}&15F&30F-3h\\
\text{left on}&30F-5h&60F-15h .
\end{array}
\]
The upper left comes from the product law, and the off-diagonal
counts apply the one-gap rule to the corresponding two cells.
For the lower right, start with state \((3,1,0)\); after the first
empty cell and \(M\) the state is \((6F-h,5h,0)\). The second empty
cell and the last transitive cell then give \(60F-15h\) by (1).
Thus turning off one empty return and turning on the other changes
the total by only \(2h\), even though either bit on its own moves
by order \(F\). For transitive \(M\) of size \(b\ge1\), the exact
adjacent odd pair is \(30\cdot2^b+25,\ 30\cdot2^b+27\) on \(b+9\)
vertices. There are no edits on any other arc. Each of the two
nearby boards has two nonsingleton strong components, and the
intermediates are far away. This is not a single-arc unit seam,
but is an arbitrarily high exact neighboring-count family from
a compensated two-comparison exchange. The uncovered step toward
cofiniteness is to vary \(F\) more freely while preserving or
compensating the \(h\) in the residual; a large family of \(F\)'s
alone would not give that step.

## 3. Maximum size has three different answers

Write \(q=H(T)>1\). Ordinary possible sizes, if any, form a ray from
the least size, by appending universal sources. **There is no finite
maximum size** without a nontriviality restriction. Strong components
are ordered and their counts multiply. If “active size” counts just
vertices of nonsingleton strong components, then its maximum at \(q\)
is the maximum of \(\sum n_{\mathrm{strong,max}}(q_i)\) over
multiplicative partitions \(q=\prod q_i\) into attainable strong
counts \(q_i>1\). The minimum order is the analogous minimum of the
sum of the least strong orders. This is an exact, finite inverse:
the Busch theorem gives
\[
n_{\rm strong}\le1+\lfloor 3\log_5 q\rfloor
\]
for each strong query, so enumeration needs no unproved
stabilization assumption. It is not a theorem that every fibre
is nonempty.

The rail \((1)^a(2)^b\), with transitive middles of the indicated
sizes and all returns on, is strong when \(a+b>0\) (the one-cell
case is itself a directed cycle). For two or more returns, the
long forward arc between extreme rail sites and the backward rail
put all rail sites on a closed directed walk; every interior lies
between its two rail sites in the forward direction. It gives
\[
q=3^a5^b,\qquad n=1+2a+3b .
\]
This is the **largest possible strong order** for \(0\le a\le20\)
and arbitrary \(b\ge0\), not both zero, by the Busch bound and
\(2\le3\log_5 3<2+1/20\). For other \(a\) it is a constructive lower
bound. For *all* \(a,b\) the **maximum active order** is exactly
\(3a+4b\): use separate 3- and 4-vertex cells for equality, and on
each strong factor \(3^i5^j>1\) the Busch bound gives order at most
\(3i+4j\). For \(j\ge1\) use \(3\log_5 3<3\);
for \(j=0\), check \(i=1\) directly from the bound and use
\(1+3i\log_5 3\le3i\) for \(i\ge2\).
For instance \(H=125\) on a strong 10-site rail is strong-order
optimal, whereas 12 active sites are possible via three components.
This distinction is lost if one only counts planted paths or treats
all unused comparisons as independent.

Equation (1) also gives a terminating inverse specifically in
the rail family. For a given \(q\), every used middle has
\(|M|\le\lfloor\log_2 q\rfloor\) by \(A\ge2^{|M|}\) and monotonicity.
Use the bound on strong order to stop at a precise vertex budget.
When storing the same \((Z,P,S)\) at several costs one can keep
the least cost for a shortest continuation, or keep both extrema
for order questions (no balancing new constraints). At finite
height with a restricted bank, processing increasing \(Z\) works:
the only flat step in a reachable all-reversed rail is its first
empty cell. For nonempty middles \(P'<Z'\); for an empty one a flat
step would require \(P=Z,S=0\), which occurs only at the start.
After the first empty cell \(Z=P=S=1\), and the following step
strictly increases. When \(Z>P\) or \(S>0\), an empty append also
has \(P'<Z'\).

## 4. Two sharp ways to narrow the proof search

**Sparse subclass A.** Use transitive nonempty middles of odd size,
with at most one empty between them and no terminal empties. A move
with a nonempty \(b\) multiplies the previous count by at least
\(1+2^b\). If preceded by one empty, the pair multiplies it by at
least \(1+2^{b+1}\), since before that empty \(S=0\) and the new count
is \(2(1+2^b)Z-P\), with \(P\le Z\). This inequality also works
for the first charged symbol, using \(P=Z=1\). Thus the total
reciprocal weight of the alphabet at exponent 1 is bounded by
\[
\sum_{b\ge1,\ b\ {\rm odd}}
 \left(\frac1{1+2^b}+\frac1{1+2^{b+1}}\right)
=\sum_{n\ge1}\frac1{1+2^n}<1 .
\]
By continuity this remains \(<1\) at some exponent \(\sigma<1\).
Summing the geometric series over words proves \(O(X^\sigma)\)
distinct values up to \(X\).

**Sparse subclass B.** Allow arbitrarily long empty seams but
only odd nonempty transitive middle sizes \(b\ge3\) (odd planted
cycles of lengths at least five). Appending \(k\) empty returns
creates \(\lfloor k/3\rfloor\) vertex-disjoint directed triangles
on the newly added rail vertices, disjoint from the prefix.
So the OCF multiplies its lower bound by \(3^{\lfloor k/3\rfloor}\).
A charged letter of \(k\) empties followed by a positive \(b\)
has height cost at least \(3^{\lfloor k/3\rfloor}(1+2^b)\).
The sum of all reciprocal costs is \(< (9/2)(1/6)=3/4\) at
exponent 1, and remains \(<1\) just below 1. A terminal run of
empties changes the summed weight by a converging geometric
factor. Again the entire chart is \(O(X^\sigma)\) for some
\(\sigma<1\). In both bounds the exponent counts labelled words
from above, not an assertion of uniqueness of their readings.

This gives a specific design constraint: alternating one empty
seam among odd cells does not give enough absolute coverage, and
allowing long empty seams without the triangles does not repair it.
Keep long empty seams *and* triangles, or use a bank of middles
with independent \(h\) and \(A\) (and not merely more copies with
the same ratio). A particularly targeted next calculation is a
small residual transfer with one more chord:
the gap-on count has differential \(2F_1\,\Delta F_2-h_1\,\Delta h_2\).
Search for extension moves changing this small linear combination
rather than either coordinate by itself. The bare gap switch has
change \(F_1F_2-h_1h_2\ge (8/9)F_1F_2\), so it is designed for a
coarse scale, not for a unit residual.

## 5. Finite receipts

For one restricted bank, use every \((h,A)\) from tournaments on
1–6 vertices (retain a shortest realizing middle), all transitive
sizes 7–17, and the empty middle. On \(1\le H\le120000\) the
all-reversed rails reach **24,656** distinct values. There are **225,144**
visited transfer states \((Z,P,S)\) through that cutoff. The bank has
39 distinct \((h,F)\) pairs from sizes 1–6. This is a certificate
of a scoped chart only; it does not certify strong-order minima
of unrestricted tournaments or any new first occurrence of a
Hamilton-path count in the entire spectrum.

Direct construction and independent subset path counting give
the following (size, count) pairs, listing the middle sizes with
all middles transitive except the marked one:

| middle sizes | order | \(H\) |
| --- | ---: | ---: |
| 1,0,2 | 7 | 29 |
| 1,0,0,1 | 7 | 31 |
| 1,0,3,0,1 | 11 | 313 |
| 1,0,2,0,1,0,6* | 18 | 80557 |

The marked six-middle has backward pair mask 16
(\(h=17,A=224\)). The last word is a short strong rail witness for
a height already noted by Royle, not an improvement to the known
global consecutive prefix. Row masks for the last host are
\(262138,262140,262129,262068,262112,262080,261896,261440,261632,
260224,129536,192512,253952,245760,229376,196608,133120,1024\)
(bit \(v\) denotes an arc to \(v\), zero-based).

Replay the finite chart with this Python 3 fragment (the sole equal
height successor is handled by taking a second round for \(Z=1\)):

~~~python
from itertools import combinations

def readings(n, mask):
    a = [0] * n
    for j, (u, v) in enumerate(combinations(range(n), 2)):
        if mask >> j & 1: u, v = v, u
        a[u] |= 1 << v
    U = (1 << n) - 1
    dp = [[0] * n for _ in range(U + 1)]
    H = [1] + [0] * U
    for s in range(1, U + 1):
        for v in range(n):
            if not (s >> v & 1): continue
            t = s ^ (1 << v)
            dp[s][v] = 1 if not t else sum(
                dp[t][u] for u in range(n) if a[u] >> v & 1)
        H[s] = sum(dp[s])
    return H[U], sum(H[s]*H[U^s] for s in range(U+1))

bank = {readings(n,m) for n in range(1,7)
        for m in range(1 << (n*(n-1)//2))}
assert len(bank) == 39
bank |= {(1,1 << n) for n in range(7,18)}
N = 120000
D = {1:{(1,0)}}
count = 0
for z in range(1, N+1, 2):
    todo = list(D.get(z,()))
    for p,s in todo:
        count += 1
        for P,S,Z in [(z,p-s,2*z+2*s-p)]+[
                (h*z,0,h*z+A*(z+s)) for h,A in bank]:
            if Z > N: continue
            ds = D.setdefault(Z,set())
            if (P,S) not in ds:
                ds.add((P,S))
                if Z == z: todo.append((P,S))
assert (len(D),count)==(24656,225144)
~~~

The finite branch bank, [one-apex interaction restriction](../chanpak_graceful_ternary_20261115/GRACEFUL.md),
[actual binary descendants](../h25_children_f1_hecke_20261130/README.md)
and [corrected fork at 63](../chanpak_63_binary_fork_clone_20261208/README.md)
all separate an exact scalar read from a valid continuation. On
these rails that separation is explicit: two readings for the
middle, one extra signed state for the run, and no need to retain
all opened paths in order to compute the next count.
