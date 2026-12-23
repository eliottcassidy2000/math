# Affine markings in every order via the odd Hall subgroup

**PROVED.** Let \(G\le S_n\) have a normal odd Hall subgroup \(H\).
Thus \(|H|\) is odd and \(G/H\) has order a power of two. There is
a \(G\)-equivariant surjection from labeled tournaments to labeled
\(G\)-even graphs inducing a **bijection of types**. It preserves,
element by element, all odd-order automorphisms in \(G\), and every
labeled fiber has size a power of two. The map keeps the entire
even-weight part of the input on each \(H\)-orbit of edges, given
an invariant reference orientation.

If \(G/H\) is cyclic we give an algorithm requiring no ranking or
matching of catalogues. It includes all affine field markings
of odd prime-power order and a transitive marking in every order.
The general existence proof also includes the full affine group
of the ring \(\mathbb Z/n\) for **every** \(n\).

The starting point is the [five-name map](tournament-five-affine-royle-correspondence.md).
The hostile instance is the empty graph for the full symmetric group,
as in [THM-4722](../01-canon/theorems/THM-4722-no-equivariant-bijection-tournaments-even-graphs-for-every-n-sylow-hall-violator.md).
Evenness here means that every element of the graph stabilizer in
\(G\) reverses an even number of edge orientations, relative to any
chosen directions. Dropping the marking can change this predicate.
For example the path \(3,0,1,2\) together with isolated vertex \(4\)
is odd under path reversal. That reversal is not affine modulo five,
since the affine map exchanging 0 and 1 fixes 3. Its marked stabilizer
is trivial. The construction supplies neither an unmarked equivariant
map nor equality of the counts of labeled objects.

## Taking the means on odd orbits

Let \(E\) be the unordered pairs and \(I=E/H\). Every \(i\in I\)
has odd size. Choose an \(H\)-invariant tournament \(T_0\) by
orienting a representative edge in each orbit and transporting.
No element of \(H\) can swap its endpoints. Identify a tournament
with the vector \(x\) of its disagreements with \(T_0\), and a
graph with its incidence vector, both in \(\mathbf F_2^E\).
Write
\[
 a_i=\sum_{e\in i}x_e,\qquad b=x+\iota a,\qquad
             (\iota a)_e=a_{He}.
\]
Thus \(b\) has even weight on each orbit. This sum is a mean in
characteristic two because the orbit sizes are odd.

Normality implies that \(gT_0\) is again \(H\)-invariant. Its
disagreement vector is \(\iota t_g\) for some \(t_g\in\mathbf F_2^I\).
Write \(P_g\) for the permutation of the orbit coordinates. Then
\[
 \begin{array}{ll}
 \text{tournament}&(a,b)\longmapsto(P_ga+t_g,gb),\\
 \text{graph}&(y,b)\longmapsto(P_gy,gb).
 \end{array}
\]
For a graph fixed by \(g\), the sign exponent is
\(t_g\cdot y\), because the even part contributes zero.
The action on means factors through \(G/H\).

For a fixed \(b\), set \(Q=G_b/H_b\), where \(H_b=G_b\cap H\).
On tournament means the affine action of \(Q\) is **free**.
Indeed a fixed mean would give the actual invariant tournament
\(T_0+\iota a\) for a lift of a nonidentity element of \(Q\).
Any such lift has even order, and its involutory power reverses
some pair. On graph means, a vector is admissible precisely when
all elements of its \(Q\)-stabilizer have positive sign.

The number of admissible graph orbits is exactly \(2^{|I|}/|Q|\).
To see this average
\[
          \sum_{y:P_g y=y}(-1)^{t_g\cdot y}
\]
over \(Q\). Each orbit contributes one or zero according to the
stabilizer character. For a nonidentity coset the sum vanishes,
since freeness implies \(t_g\notin\operatorname{im}(1+P_g)\),
and the orthogonal complement of that image is the fixed space of
the permutation \(P_g\). Only identity contributes.
This is the affine fixed-point argument of
[THM-4724](../01-canon/theorems/THM-4724-affine-fixed-point-criterion-restricted-twisted-burnside-for-every-submodule-even-n-switching-half-and-the-dc-obstruction-to-uniform-circulant-rules.md)
applied separately above each residual vector.

Choose one \(b\) per residual orbit, pair the equal numbers of
mean orbits there and extend from representatives by \(Q\).
Freeness makes this well-defined. Transport to the remaining
vectors \(gb\) by \(g\). The \(Q\)-equivariance removes dependence
on the transporter. For a deterministic implementation, use the
least representatives in fixed coordinate orders and pair by
rank, or use the cyclic algorithm below. Output \(b+\iota y\).
Every element of \(H\) fixes the input exactly when it fixes \(b\),
equivalently when it fixes the output. All odd-order elements
lie in \(H\). The labeled fiber over a graph has cardinality
\(|Q_y|\), by freeness and transitivity on the matched orbits.

## Cyclic quotients without catalogue ranking

Work at a chosen \(b\). Suppose \(Q\) is cyclic of order \(r\).
If \(r=1\), keep the means. Otherwise write the generator on
tournament means as \(\alpha x=P x+t\) and its graph action as
\(P\). On a cycle of \(P\) of length \(l\) put \(R\) for rotation
by one. By changing the origin of the tournament vector we can
move all offsets on the cycle to its first bit. This amounts
to adding a vector \((1+P)v\) to \(t\), which pairs to zero with
every \(P\)-fixed graph. For powers \(P^k\) the analogous change
is \((1+P^k)v\), also invisible on fixed graphs. Call the cycle
negative when the remaining bit is one.

A negative cycle necessarily has \(2l\mid r\), since after
\(l\) steps it is complemented. There is a negative cycle of
length \(m=r/2\). Otherwise the half-power of the generator fixes
zero on every normalized cycle, contradicting freeness. Select
one such cycle and denote its word by \(u\).

### Removing all the other offsets

On another negative cycle \(j\) of length \(l\mid m\), let
\[
 (F_j u)_a=\sum_{i\equiv a\bmod l}u_i,\qquad z_j=x_j+F_j u.
\]
Since \(F_j R=R F_j\) with the respective lengths and
\(F_j e_0=e_0\), the offset cancels. For positive cycles set
\(F_j=0\) and \(z_j=x_j\). The action is now
\[
                 (u,z)\longmapsto(Ru+e_0,Rz).
\]
Use the transpose change on graph coordinates. In the new
coordinates \((\beta,w)\) the old graph word on the selected
cycle is \(\beta+\sum_jF_j^\top w_j\), and the other words
are \(w_j\). Indeed the binary pairing is then
\(u\cdot\beta+\sum_j z_j\cdot w_j\).
Thus the sign test for every stabilizing power uses just the
selected cycle in the new coordinates. Retain \(w=z\).

Let \(d\) be the common rotation period of the tuple \(z\).
At a least rotation of \(z\), the remaining group has generator
\(\alpha^d\) on the selected cycle and order \(r/d\). Its action
is free because an element fixing \(u\) and \(z\) would fix the
original means. When \(d>1\) apply the same algorithm recursively
to this strictly smaller group, then undo the rotation in the
graph coordinates. The stabilizer equivariance of the recursion
makes every choice of transporting rotation equivalent. When
\(d=1\) the problem has become a single twisted cycle.

### The single twisted cycle

Here is the needed case of the
[derivative necklace bijection](../05-knowledge/results/circulant_necklace_bijection_20261020/CIRCULANT_NECKLACE_BIJECTION.md).
Write \(D=1+R\). The word \(Du+e_0\) has odd weight and rotates
normally under \(u\mapsto Ru+e_0\). Every odd word has two
such preimages, differing by the complement, the half-power
of the generator. Thus tournament types correspond to necklaces
of odd weight. If a graph word has least period \(h\), the
generator of its stabilizer has sign equal to the parity of one
period. The desired necklaces have even weight in their primitive
period.

On ordinary necklaces apply \(D\). Odd weight means no predecessor.
For even total weight there are two complementary word predecessors.
After translating by \(h\) a predecessor changes by the weight
of one period modulo two. Thus the predecessors give two distinct
necklaces precisely when the primitive period has even weight,
and otherwise give one. At a vertex with two predecessor necklaces
cut the incoming edge from the lexicographically greater one, using
least rotations. Each source follows retained arrows to exactly one
cut edge, and the target of that edge is its output. Indeed the
retained indegrees and outdegrees are at most one, so a source
path cannot enter a cycle. Reversing the traversal from the cut
predecessor gives the inverse. Since \(m\) is a power of two,
\(D^m=0\) and the edge into zero from the all-ones word is cut,
so at most \(m\) steps suffice. Apply the actual derivatives on
words to preserve rotation phase. This finishes the recursion.
The inverse on types undoes the transpose changes and the same
residual choices in reverse order.

## The markings

A marking of an abstract \(n\)-set is a naming up to \(G\). It
has \(n!/|G|\) possible values, and the prescriptions transport
to all markings under simultaneous relabeling. Fix the reference
orientation, orders and generators once on the named model.
They specify a construction without implying uniqueness.

* For any odd prime power \(q\), take
  \(G=\operatorname{AGL}(1,q)\). Its normal odd Hall subgroup
  consists of translations and odd-order multipliers. The quotient
  is cyclic of order \(2^s\) where \(s=v_2(q-1)\). The \(H\)-orbits
  of pairs are differences modulo sign and odd multipliers, so
  there are \(2^{s-1}\) means. The generator rotates them with
  one twist because its half-power is multiplication by \(-1\)
  modulo odd multipliers. In particular at five the group has
  index six in \(S_5\), and the two mean bits transform by
  \((a,b)\mapsto(1-b,a)\), the Gaussian quarter-turn. This is
  a realization of the same marked correspondence problem as the
  five-name construction. The exact pairing may depend on conventions.
* For the full affine group of \(\mathbb Z/n\), write \(n=2^e m\)
  with \(m\) odd. The group is the direct product of the two affine
  groups on the CRT factors. The first is a 2-group. On the second,
  all translations and odd-order units give a normal odd Hall
  subgroup. Thus take the identity on the first factor and that
  subgroup on the second. For even \(n\) this generally omits
  translations of even order. The quotient need not be cyclic
  even for odd \(n\).
* To use the recursive rule in every order, one may take just
  cyclic translations. A larger transitive option uses that same
  ring subgroup \(H\) and adjoins a single map acting by \(+1\)
  on the first CRT coordinate and by multiplication by a unit
  of maximal 2-power order on the second. The cyclic quotient
  acts transitively on the first coordinate, and \(H\) contains
  all translations on the second. At odd prime orders this
  recovers the entire affine group.

## Checks

**FINITE-EXACT.** The [checker](../04-computation/experiments/tournament_affine_odd_hall_mean_correspondence.py)
tests all \(2^{\binom n2}\) labeled boards and every allowed
renaming in the full ring affine groups through \(n=6\), and
also the cyclic groups at four and six. It tests odd stabilizers,
the entire labeled image, orbit injectivity and power-of-two fibers.
The noncyclic local fallback uses rank pairing. Separate tests
exhaust signed cycles of mixed lengths and orders up to sixteen.

| Full ring affine action | Types | Relatively even labeled graphs |
|---:|---:|---:|
| 1 | 1 | 1 |
| 2 | 1 | 1 |
| 3 | 2 | 4 |
| 4 | 8 | 30 |
| 5 | 52 | 856 |
| 6 | 2736 | 31096 |

At five the graph fibers consist of 720 singletons, 120 pairs and
16 quadruples. The even part is kept literally at every step.
No Hamiltonian path statistic is assumed to be invariant.

    python3 -B 04-computation/experiments/tournament_affine_odd_hall_mean_correspondence.py
    python3 -OB 04-computation/experiments/tournament_affine_odd_hall_mean_correspondence.py
