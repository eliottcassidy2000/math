# Tournament symmetries, marked elliptic charts, and the level-seven cable slopes

## What the dictionaries classify

[Mazur's theorem](https://doi.org/10.1007/BF02684339) classifies rational torsion
of elliptic curves over $\mathbb Q$: cyclic orders $1,\ldots,10,12$, or
$C_2\times C_{2m}$ for $1\le m\le4$. Its odd options are $1,3,5,7,9$.
It is a classification of rational point groups, not of curves or of
the symmetries of their pictures.

For tournaments the exact counterpart on **abstract automorphism groups**
is [Moon's theorem](https://doi.org/10.4153/CJM-1964-050-9): every finite
odd-order group occurs and no other group occurs. Necessity follows
because an involution swaps the ends of some arc, and Cauchy's theorem
then rules out even order. By [Feit–Thompson](https://msp.org/pjm/1963/13-3/pjm-v13-n3-p01-p.pdf)
these groups are solvable. So the
[Gorenstein–Lyons–Solomon simple-group dictionary](https://www.ams.org/books/surv/040/03/)
contributes only $C_p$ for odd primes as composition factors; it does not
recover extensions, vertex actions, or single tournaments. Alternating,
Lie-type and sporadic simple groups can occur as symmetries of other
objects in the project, not as nonabelian simple factors of the
automorphism group of a tournament. For example orient the cyclic
11-gon by forward differences $1,\ldots,5$. Forward-distance $d$ arcs
have exactly $5-d$ common out-neighbors, so automorphisms preserve the
directed cycle of distance-one edges. Its full group is $C_{11}$, which
Mazur excludes as rational elliptic torsion.

## A000568 and the blue/black atlas are different resolutions

Let $O(\lambda)=\sum_i\lfloor\lambda_i/2\rfloor+
\sum_{i<j}\gcd(\lambda_i,\lambda_j)$ for a vertex permutation of cycle
lengths $\lambda$, and $z_\lambda=\prod_d d^{m_d}m_d!$. $O$ is the
number of edge orbits, counting cyclic distances within each cycle and
relative position between cycles. To fix a tournament without converse,
all cycles must be odd (an even cycle swaps an antipodal edge). Each
admitted orbit allows two initial orientations. This is the
[Davis Burnside sum](https://oeis.org/A000568)
$\sum_{\lambda\ {\rm odd}}2^{O(\lambda)}/z_\lambda$.

To fix up to converse at the labeled level, an edge must change
orientation at each application. Any odd cycle of length $>1$ fails,
and at most one fixed vertex is allowed. In an even cycle the antipodal
edge returns swapped after half the cycle length, so that length must
be $2\bmod4$. For these types all non-antipodal edge orbits are even
and all antipodal edge orbits have the required reversal. The same
sum over the admitted signed types counts self-converse isomorphism
classes: for each such class the number of pairs (labeling, anti-map)
is $n!$, since anti-maps form one coset of its automorphism group.
If $A_n$ is ordinary and $S_n$ self-converse, converse-merging gives
$(A_n+S_n)/2$. For example $n=5$ gives $(A_n,S_n,\mathrm{merged})=(12,8,10)$.

Counts still do not give the wiring. In the
[repo's tiling convention](../../../07-reflections/the-blue-black-flip-lines-are-an-even-graph-plus-a-t-join-grid-reflection-is-the-complement-opus-20260701.md),
a line pairs a path-framed tiling with the one obtained by flipping
all free bits. Blue means the tiling is fixed by the grid reflection
representing converse, not merely that the underlying class is
self-converse. Black lines between distinct merged nodes occur in
reflection pairs. Recovering a local chart, counting classes, and
remembering which two frames form a line are different operations.

### An exact blue readout from half a path

In a self-converse tournament let $G=\mathrm{Aut}(T)$ and choose an
anti-involution $\sigma$. Such a choice exists: the square of an
anti-automorphism belongs to $G$ of odd order, so an odd power of the
anti-map is an involution. Every two anti-involutions $\sigma,\tau$
are conjugate by $G$: their product $h=\tau\sigma$ has odd order,
$\sigma h\sigma=h^{-1}$, and $h^k\sigma h^{-k}=\tau$ for $2k=1\bmod |h|$.

Write $F_\sigma$ for the number of paths satisfying
$\sigma(P)=\operatorname{reverse}(P)$. A path order determines its
reversal permutation uniquely, and $G$ acts freely on path orders.
Counting fixed framed paths over the conjugacy class of $\sigma$
therefore gives the number of blue tilings at $T$:
$$b(T)=F_\sigma/|C_G(\sigma)|.$$
To compute $F_\sigma$, choose one vertex from each transposed pair
of $\sigma$, then count Hamilton paths on the chosen set whose
last vertex $v$ can cross the middle seam. For even order require
$v\to\sigma(v)$. For odd order require $v\to r$, where $r$ is the
unique fixed vertex (there cannot be two). The remaining half is
forced by reversal. This is a marked endpoint count, not a group order.

The masks $(2,4,9,19,7)$ and $(6,4,8,19,7)$ both give rigid
self-converse tournaments with $H=9$: both have ordinary group $1$
and signed group $C_2$. They have respectively **3 and 1 blue
tilings**. The included replay independently checks the automorphisms,
the path counts, and the folded calculation. This is a small exact
obstruction to using even the signed group plus height as the
dictionary for the line data.

Likewise keeping labeled cyclic triples recovers the path-cover
profile, but not A000568: a directed triangle followed by two
singletons and the same triangle between two singletons have exactly
the same cyclic triple. The former is chiral, the latter self-converse.
Full addressed four-vertex flags can recover more. For each fixed
reference let $y_i=\pm1$ be its incident signs. The addressed spoke
sum gives $y_i+y_j+y_k$ on every triple. If there are at least four
nonreference vertices, compare triples with the same two other
vertices to recover any difference $y_i-y_j$, then use one sum
to fix the common offset. Doing this for every reference recovers
the board, not just its height. This uses overlap addresses in an
essential way, beyond the [local Weierstrass alphabet](../tournament_weierstrass_atlas_20261206/README.md).

## The actual elliptic and modular bridges

For the smooth chart $Y^2=X^3+pX+q$, its three finite roots label
the **nonzero points of $E[2]$** as $(z_i,0)$. Thus forgetting
their order is precisely the level-two forgetful operation:
$\mathrm{GL}_2(\mathbb F_2)=S_3$. Keeping the ordered pair of distinct
nonzero points marks a basis. On the modular side $X_0(N)$ retains
a cyclic subgroup, $X_1(N)$ a chosen point of order $N$. The
[modularity theorem](https://www.ams.org/jams/2001-14-04/S0894-0347-01-00370-8/S0894-0347-01-00370-8.pdf)
matches an elliptic curve over $\mathbb Q$ with a weight-two newform
at its conductor. An arbitrary complex tournament chart is not a
rational elliptic curve and has no asserted newform of its own.

## From the two forbidden indices to a genuine index-seven torus lattice

Index odd counts as $2k+1$ from zero or $2k-1$ from one. The two
forbidden values appear at $(3,10)$ or $(4,11)$, respectively.
In the earlier [LRC CRT work](../../../07-reflections/lrc-n14-metagraph-crt-proof-s524.md)
these are also genuine paired residues seven apart. As torus slopes
they are different primitive curves, but on a fixed oriented torus
their intersection determinant is $3\cdot11-4\cdot10=-7$.
In particular they generate exactly the index-seven sublattice
$b-a=0\bmod7$. They give the same projective line mod seven and
different lines mod two. More generally adjacent $(k,k+7)$
slopes have determinant $-7$ and, when both are primitive, give the
same subgroup label mod seven.

On $E=\mathbb C/\langle1,\tau\rangle$, the common line corresponds
to the subgroup generated by $(1+\tau)/7$ in $E[7]$. Adjoining
that point to the period lattice gives a degree-seven cyclic
isogeny, a literal level-$\Gamma_0(7)$ marking. This is a complex
marked statement, with no automatic rationality and no tournament
conductor. The torus knots $T(3,10)$ and $T(4,11)$ are not equal;
their genera are 9 and 15. Cabling also needs a named companion.
The [cable formula](https://msp.org/agt/2005/5-3/agt-v5-n3-p13-s.pdf)
$\Delta_{K_{p,q}}(t)=\Delta_K(t^p)\Delta_{T(p,q)}(t)$ is a useful
model of micro-to-macro growth that preserves an actual boundary
label. The closest proved tournament analogue is substitution
through a complete addressed path-cover interface (ordinary ordinal
join multiplies counts); an unmarked knot or one number is not
enough data for arbitrary gluing.

The index-seven lattice is an exact link between the two chosen cable
patterns and elliptic level structure. It does not prove the
Chan–Pak exclusions or predict new ones. The repository's
[microcosm certificate](../microcosm_squaresum32_metagraph_selector_20261116/MICROCOSM.md)
gives the different, physical continuation: once 63 occurs,
ordinally adjoining a directed triangle gives 189, 567, and every
later member of that tripling chain. The transferable principle is
to keep the seam marking while growing, not to promote an index
coincidence to a spectrum theorem.
