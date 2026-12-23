# Odd stabilizers in the tournament correspondence for solvable groups

**PROVED.** Let a finite solvable group \(G\) permute the vertices of a
complete graph. Assume this action faithful. There is an equivariant
surjection from tournaments to \(G\)-even graphs inducing a bijection on
\(G\)-orbits. For every tournament \(x\), its stabilizer is a Hall
odd-order subgroup of the stabilizer of its image. Thus the fiber size
is a power of two. The correspondence preserves every odd-subgroup
containment predicate on a type simultaneously, up to conjugacy in
\(G\).

Here \(G\)-even means positive edge sign on the graph stabilizer
in the given group. The [odd Hall construction](tournament-affine-odd-hall-mean-correspondence.md)
gives an explicit algorithm keeping even parts on edge orbits when
the odd Hall subgroup is normal. The present generalization gives
existence by induction with choices of pairings. It does not extend
this extra coordinate claim. The full symmetric action fails from
five onward by [THM-4722](../01-canon/theorems/THM-4722-no-equivariant-bijection-tournaments-even-graphs-for-every-n-sylow-hall-violator.md).

## A signed matching lemma

Let \(X\) be a finite \(G\)-set with odd-order stabilizers. Let \(Y\)
be a signed \(G\)-set, meaning a permutation action with signs on
the basis elements satisfying the cocycle rule. A point is good if
its stabilizer acts with positive sign. Odd subgroups in a stabilizer
automatically act positively. In the application \(X\) consists of
tournaments, \(Y\) of all graphs with edge sign. For a fixed graph
the sign of an element carrying it to itself is independent of the
reference orientations.

We keep auxiliary labels in the induction. For every odd subgroup
\(U\le G\), allow a finite label set \(L(U)\) with transport under
conjugation by \(G\), trivial on \(U\) itself. For \(V\le U\) require
restriction maps \(L(U)\to L(V)\) compatible with chains, identities
and transport. Every point \(z\) of either set assigns a label
\(\ell_z(U)\in L(U)\) whenever \(U\le G_z\), respecting transport
and restriction. In the initial problem all label sets are singletons.

**Hypothesis.** For every odd subgroup \(U\), every label \(a\) at
\(U\) and every \(g\) normalizing \(U\) and preserving \(a\),
the two sums
\[
 \sum_{\substack{z\in X,\ Uz=z,\ gz=z\\ \ell_z(U)=a}} 1
 \quad\text{and}\quad
 \sum_{\substack{z\in Y,\ Uz=z,\ gz=z\\ \ell_z(U)=a}}\epsilon(g,z)
 \tag{1}
\]
are equal. Here \(Uz=z\) means fixed by each element of \(U\).
The sums run over all indicated points, even the bad ones.

**Conclusion.** For solvable \(G\), we can pair the \(X\)-orbits
with the good \(Y\)-orbits so that each pair has representatives
\(x,y\) with \(G_x\le G_y\), index a power of two, and equal
labels at \(G_x\).

### Elementary group fact

An extension by a normal 2-group with odd quotient has a complement,
and all complements are conjugate by that 2-group. To see this,
induct on the kernel. In a nontrivial kernel use the characteristic
subgroup of central elements of order dividing two. This is a
nontrivial elementary abelian 2-group \(A\). Pass to the quotient
by \(A\), apply induction, then work in the preimage of a complement.
For conjugacy, first arrange that the complements have the same
image modulo \(A\). It remains in both cases to handle kernel \(A\).

For quotient \(P\) take a section with defect \(f(p,q)\in A\)
in additive notation, so \(s(p)s(q)=f(p,q)s(pq)\).
Associativity gives
\[
 f(p,q)+f(pq,r)=p f(q,r)+f(p,qr).
\]
Sum over \(r\in P\) and set \(b(p)=\sum_r f(p,r)\). Then
\(f(p,q)=p b(q)+b(p)+b(pq)\), since \(|P|\) is odd. Replacing
\(s(p)\) by \(b(p)s(p)\) removes the defect. Two splittings
differ by a cocycle \(c(pq)=c(p)+p c(q)\). Summing over \(q\)
shows \(c(p)=v+p v\) with \(v=\sum_q c(q)\), giving conjugacy.
The elementary fact needs no general Hall theorem.

### Descent when a kernel has only 2-group stabilizers

Let \(N\ne1\) be normal in \(G\) and suppose all \(N_z\) in
both sets are 2-groups. In \(X\) they are therefore trivial.
Pass to \(G/N\) acting on \(X/N\). On the signed side retain
only \(N\)-orbits whose \(N_z\) sign is trivial. Give each such
orbit the line spanned by its signed \(N\)-invariant sum, with
one of the two possible choices of sign. These are a signed
permutation basis for the quotient action. A good orbit on this
quotient side corresponds to exactly one good original orbit,
because the sign at a point of its stabilizer is its sign on the
line. Stabilizers on \(X/N\) still have odd order.

For \(U\le G/N\) odd, the new labels are \(N\)-conjugacy classes
of pairs \((C,a)\) where \(C\le G\) projects isomorphically onto
\(U\) and \(a\in L(C)\). Restrict by using the unique subgroup of
\(C\) above each smaller subgroup. Transport is well-defined and
the inner action of \(U\) on its labels is trivial because lifts
can be taken in \(C\). For an \(N\)-orbit fixed by \(U\), the
stabilizer of a representative \(z\), intersected with the preimage
of \(U\), surjects onto \(U\) with kernel \(N_z\). By the elementary
fact choose a complement \(C\) there. Assign the class of
\((C,\ell_z(C))\). All choices are conjugate under \(N_z\) and
changing \(z\) only conjugates by \(N\). These assignments respect
restriction and transport.

We verify (1) for a new label represented by \((C,a)\). Put
\(M=\{n\in N:nCn^{-1}=C,\ n a=a\}\). A quotient element
preserving that label has a lift \(g\) preserving this very pair,
by adjusting by \(N\). In particular \(g\) normalizes \(M\).
Among original points fixed by \(C\) with label \(a\), each
\(N\)-orbit meeting this set meets it in **one** \(M\)-orbit.
Indeed if \(z,nz\) belong then \(C,n^{-1}Cn\) are complements
in the same extension at \(z\). Composing \(n\) on the right
with a suitable element of \(N_z\) makes it normalize \(C\).
It then preserves the label by transport.

On these points the \(M_z\) sign is trivial exactly when the
\(N_z\) sign is trivial. If a negative \(n\in N_z\) exists, its
conjugate \(nCn^{-1}\) and \(C\) lie in the positive kernel
inside the extension at \(z\). Both project onto \(U\). Apply
the elementary conjugacy fact there with its smaller 2-kernel
to adjust \(n\) by a positive member of \(N_z\) to normalize
\(C\), hence also its label. This gives a negative element of
\(M_z\).

Consequently the signed line for a surviving \(N\)-orbit restricts
to its signed \(M\)-invariant line on this subset, compatibly
with \(g\). The two quotient traces in (1) therefore equal the
traces of \(g\) on the \(M\)-invariants of the corresponding
original subsets. Each is the average of the original traces
for \(gm\), \(m\in M\), by the averaging projection over the
rationals. Equation (1) gives the desired equality.

Apply induction on \(|G|\) in this quotient. For a matched pair
of quotient orbits, take representatives whose quotient
stabilizers are related by inclusion of 2-power index. The
original \(X\)-stabilizer projects isomorphically onto the
smaller one. Its matched label at that subgroup ensures that
the original \(Y\)-point can be moved by an element of \(N\)
so its stabilizer contains this **same** lift and agrees on its
original label. The remaining kernel of the projection is a
2-group. This proves the required conclusion over \(G\).
The labels are essential in this argument when different
complements of \(N\) in the ambient preimage have the same
quotient but need not be conjugate in \(N\).

### Descent through a normal odd subgroup

Now let \(N\ne1\) be normal of odd order. Partition both sets
by the conjugacy class in \(G\) of \(N_z\). In a given class
take its representative \(K\le N\) and keep exactly the points
with \(N_z=K\). Their symmetry group is \(B=N_G(K)\), and
orbit and goodness questions agree with those before restriction
on this class, since the full point stabilizer lies in \(B\).

Equation (1) persists for \(B\) on the exact stratum. To see this
fix \(U\le B\) odd, a label at \(U\) and \(g\in B\) as in (1).
First impose that \(K\) fixes the point. On the fixed points being
counted, \(N_z\) is normalized by \(U,g\). Give each such point
weight
\[
  \sum_{K=K_0<K_1<\cdots<K_j\le N_z}(-1)^j
\]
with all terms normalized by \(U,g\), including the chain of
length zero. This is one when \(N_z=K\), and zero otherwise,
by inserting or removing the maximum \(N_z\). For each fixed
chain in \(N\) the point conditions amount to being fixed by
\(UK_j\) and \(g\) with the specified label on \(U\).
The product \(UK_j\) is an odd subgroup normalized by \(g\).
Sum (1) for this larger subgroup over its \(g\)-invariant labels
restricting to the specified one. No other label contributes a
fixed point. This proves equality on each chain and hence on the
exact stratum.

If \(K=1\), use the preceding descent with \(N_z=1\). If
\(K\ne1\), divide \(B\) by \(K\), which fixes every point and
has trivial signs. For an odd subgroup of \(B/K\), use its full
preimage in \(B\) for labels and (1). That preimage is odd and
the action of \(K\) on its labels is trivial. Apply induction to
\(B/K\) and take preimages of the matched stabilizers. The index
and labels are preserved.

Every nontrivial finite solvable group has a nontrivial normal
subgroup of odd order or a nontrivial normal 2-subgroup. Take a
nontrivial primary part of the last nontrivial derived subgroup,
which is abelian. The two descents therefore suffice. The trivial
group case is equality of counts separately in each label at
the identity. This proves the lemma.

## Applying the lemma

A tournament stabilizer has odd order, since an involution would
interchange the endpoints of a directed edge. For any odd
\(U\le G\), choose a \(U\)-invariant reference tournament by
orienting representatives on its edge orbits. For \(g\in N_G(U)\)
the action on \(U\)-fixed tournament words is \(x\mapsto Px+t\)
for a permutation \(P\) of the edge orbits. On \(U\)-fixed graphs
the action is \(y\mapsto Py\) with sign \((-1)^{t\cdot y}\)
when \(Py=y\), since all orbit sizes are odd. The signed sum
over this fixed space is its size if \(t\) is in the image of
\(1+P\) and zero otherwise, exactly the number of fixed tournament
words. This is (1), the fixed-point mechanism in
[THM-4724](../01-canon/theorems/THM-4724-affine-fixed-point-criterion-restricted-twisted-burnside-for-every-submodule-even-n-switching-half-and-the-dc-obstruction-to-uniform-circulant-rules.md).

The lemma now gives the matched orbits. Send the representative
\(x\) to \(y\) and extend equivariantly. The inclusion of stabilizers
makes the extension well-defined. Its fibers have the indicated
index. Finally, if an odd subgroup acts on the cosets of a Hall
odd-order subgroup of a solvable group, it lies in a conjugate
of that Hall subgroup by the Hall subgroup theorem for solvable
groups. Here is a direct justification avoiding use of that theorem.
Induct on the order of the ambient solvable group and factor out
a nontrivial normal odd or 2-subgroup \(N\) as above. The image
of the Hall odd subgroup is again Hall by the index formula.
After quotient conjugacy a given odd subgroup lies in the product
of the Hall subgroup with \(N\). For odd \(N\) this product is
itself the Hall subgroup, by maximal order. For a 2-group \(N\)
use the elementary conjugacy fact over the given subgroup's
image, lifting once from that subgroup and once inside the Hall
subgroup. This gives simultaneous preservation of the claimed
containment predicates on types.

## Why a composition factor of order sixty obstructs every matching

**PROVED for arbitrary permutation groups.** The power-of-two
fiber property above is compulsory for **any** equivariant map
inducing a bijection on types. In particular every stabilizer of
a good graph, including the group \(G\) at the empty graph, must
have a Hall odd-order subgroup. Thus an \(A_5\) composition factor
of \(G\) suffices to forbid such a map.

Here is the determinant argument. In the signed Walsh calculation of
[THM-4721, Theorem W](../01-canon/theorems/THM-4721-twisted-burnside-on-odd-fixed-point-sets-sylow-refinement-of-even-graphs-and-tournaments-components-walsh-basis.md)
use \(G\) on the \(m\) pairs in place of the symmetric group.
The invariant functions have both the tournament orbit indicators
and the signed orbit sums of graph monomials as bases over
\(\mathbf Z[1/2]\). Indeed the Walsh matrix has inverse its
transpose divided by \(2^m\), and signed invariance permits
exactly one coefficient per good orbit. For the resulting
evaluation matrix \(M\), orthogonality gives
\[
 M^\top\operatorname{diag}(|G|/|G_x|)M
    = 2^m \operatorname{diag}(|G|/|G_y|).
\]
Each product runs over one representative per orbit, on the
right only good orbits. Taking determinants shows that
\(\prod|G_x|/\prod|G_y|\) is a power of two. Equivariance and
the bijection on types would make its reciprocal a product of
positive integer indices \([G_y:G_x]\), one per pair. Thus each
is a power of two. The left stabilizers have odd order.

If \(P\) is Hall of odd order in \(G\) and \(N\) is normal,
both \(P\cap N\) in \(N\) and \(PN/N\) in \(G/N\) have odd
order and power-of-two index, by factoring \([G:P]\).
Iterate down a composition series. But a Hall odd subgroup
in \(A_5\) would have order 15. Its unique Sylow five would be
normal in it, whereas the normalizer of a five-cycle subgroup
in \(A_5\) has order ten. This is impossible. In particular
this recovers the symmetric-group failure at degree five.
In fact it gives a short
proof for every \(n\ge5\). An odd Hall subgroup would contain
a Sylow three, hence \(\lfloor n/3\rfloor\) disjoint 3-cycles,
and a Sylow five, hence a 5-cycle. Supports of any two 3-cycles
in an odd group are identical or disjoint. An overlap of two
points makes their generated group transitive on four points.
For an overlap of one, conjugating one cycle by the other
produces two supports overlapping in two points. Thus the
disjoint triples form an invariant block system on all but
at most two letters. A 5-cycle cannot move five triples,
act nontrivially within a triple, or fit on the remaining
letters. This contradicts its existence.

The manuscript's chain invariant counts **sections** of
subgroups, with further conditions at a point. The normal-series
argument just proved uses **composition factors**. A Hall
subgroup need not restrict to a Hall subgroup in an arbitrary
subgroup. For instance, intersect a point stabilizer of index
four in \(A_4\) with a different point stabilizer. The two
order-three subgroups intersect trivially. There is also a
stronger test on graph objects. Even if \(G\) passes, one
relatively even graph whose stabilizer has an \(A_5\)
composition factor precludes the matching by the same argument.
