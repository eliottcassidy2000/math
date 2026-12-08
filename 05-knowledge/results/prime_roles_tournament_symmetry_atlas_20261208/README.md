# A prime-role atlas for tournaments: counts, factors, actions, and converse

A prime does not have one tournament role. The most useful exact
classification separates path-count realization, divisibility without
symmetry, and realization by a named automorphism. It extends the
[first-25 factor-birth census](../zsigmondy_strong_packets_square_wedge_20261208/README.md)
and [the finite 7/21 exclusion](../exclusion_7_21_20261103/PROOF.md).
The new main result is a **sharp price for extending a prime symmetry
past its first orbit**, with an all-order rigidity consequence for 7q.

## 1. Three distinct birth orders

Let \(b(p)\) be the least order of a tournament whose Hamiltonian
count is divisible by p, \(e(p)\) the least order of exact count p
(or infinity), and \(a(p)\) the least order carrying an order-p
automorphism. The distinct questions are:

* **2 is the parity and converse prime.** Rédei's theorem forbids
  even Hamiltonian counts, and an involutive automorphism of a
  tournament would swap the ends of some oriented edge, impossible.
  Thus all three births are absent at 2. A map to the *converse*
  is different and can have order two.
* **Every odd p has \(a(p)=p\).** A prime-order action needs a
  p-orbit, and any skew circulant on \(\mathbb F_p\) has one by
  translation. Thus \(b(p)\le p\). Relabeling full path words gives
  a free action, so \(|\mathrm{Aut}(T)|\mid H(T)\), but divisibility
  does not imply an automorphism.
* **An exact prime count p≥5 is always rigid.** If an automorphism
  existed, its group order would be p and its p-orbit induces a
  circulant. For each of its \((p-1)/2\) allowed nonzero steps,
  every one of the p starting points gives a different Hamiltonian
  word of constant step; thus its H is at least \(p(p-1)/2>p\).
  Induced insertion transfers that lower bound to the whole T.
  For p=3, every H=3 witness instead has a unique cyclic triangle
  strong component and singleton components, hence group C3.
* **7 is transported but not realized alone.** The proved forbidden
  counts 7 and21 force the prime 7 to be carried in a larger strong
  packet. The first order allowing any 7-factor is seven, and
  \(H=35\) witnesses it. The rest of the primes' exact-count
  existence is not settled by these observations.

The first-25 finite order table is:

| p | \(b(p)\) | \(e(p)\) |
|---|---:|---:|
| 3 | 3 | 3 |
| 5 | 4 | 4 |
| 7 | 7 (witness H=35) | absent |
| 11,13 | 5 | 5 |
| 17,19,23,29,31,37,41,43 | 6 | 6 |
| 47,53,59,61,67,71,73,79,83,89,97 | 7 | 7 |

These dates are for all tournaments; a minimum divisor-birth witness
is necessarily strong by component factorization. For any specified
odd p the exact count test is decidable as well: remove padding
and look only at strong orders n with \(5^{n-1}\le p^3\)
by [Busch](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3).
That is a terminating search at each prime, not a proof that all
prime searches except 7 return a witness.

## 2. A complete symmetry classification on p vertices

For p odd, the transitive-on-vertices tournaments on p sites are
exactly the circles built from a skew step set
\(D\subset\mathbb F_p^\times,\ D\sqcup(-D)=\mathbb F_p^\times\).
Cauchy's theorem gives a p-cycle if the group is vertex-transitive.
[Burnside's prime-degree theorem](https://arxiv.org/abs/math/0310200)
puts its group in the affine group (it cannot be doubly transitive,
since it preserves the arc direction). Thus the full group has form
\(C_p\rtimes C_d\), with multiplier subgroup of order \(d\).
Writing \(u=\mathrm{oddpart}(p-1)\):

* The possible \(d\)'s are **exactly the divisors of u**.
  A multiplier subgroup must have odd order since \(-1\) exchanges
  D and -D. Conversely for a subgroup of odd order d, take the first
  half of consecutive cosets in a cyclic quotient of order \((p-1)/d\).
  That interval selects one of every opposite pair, and no nontrivial
  translation in the quotient preserves it (its single entering
  boundary is fixed). Thus the stabilizer is exactly the given subgroup.
* The exact number of prime-order isomorphism classes with this \(d\)
  is
  \[
  \frac d{p-1}\sum_{d\mid j\mid u}\mu(j/d)\,2^{(p-1)/(2j)}.
  \]
  Indeed for prescribed j the step choices select a sign in each of
  \((p-1)/(2j)\) opposite coset pairs; invert divisibility and divide
  by the multiplier orbit size. Isomorphisms conjugate the unique
  regular p-subgroup, so they introduce no extra identifications
  outside the affine normalization.
* A Fermat prime has \(u=1\): the only automorphisms on these
  prime-vertex circles are translations, not a trivial group.
  For \(p\equiv3\bmod4\), maximal \(d=(p-1)/2\) has just
  two labelled step sets, the quadratic residues and their negatives,
  giving one Paley class. For \(p\equiv1\bmod4\), squareness alone
  cannot orient the circle: \(-1\) is a square. Other odd multipliers
  can still exist.
* All these circles are self-converse by \(x\mapsto-x\).
  The group extended by arc-reversing maps is
  \(C_p\rtimes C_{2d}\). For example at p=23 there are
  93 circle classes with multiplier \(d=1\) and one with \(d=11\);
  at p=89 the maximum \(d=11\) occurs in two classes.

This is a classification of the **prime-order transitive action**
and the p-orbit it forces, not of all tournaments on p vertices or
all automorphisms of arbitrary composite-degree tournaments.

### The converse quotient has real fixed words

The reflection \(x\mapsto-x\), followed by path-order reversal,
fixes a word precisely when it has the form
\(v_1,\ldots,v_{(p-1)/2},0,-v_{(p-1)/2},\ldots,-v_1\).
Select exactly one vertex from each opposite pair in the first
half and require a legal path there ending with an arc to 0.
Let the resulting count be f. The d multiplier rotations act
freely on these fixed words, so \(d\mid f\).
On the \(H/(pd)\) orbits of words under ordinary automorphisms,
the induced converse has exactly \(f/d\) fixed points:
there are exactly p affine anti-involutions \(x\mapsto a-x\);
their fixed word sets are disjoint since the product of two
distinct ones is a nonidentity translation. Conversely a fixed
orbit has some anti-map fixing a representative word in the
combined reflection/reversal action, and that map must be an
involution because its square is an ordinary automorphism
fixing the word. This is the same fixed-point correction as in
the [Chair44 inverse atlas](../chair44_ford_contact_involutions_20261208/README.md),
not a claim that the two contact graphs coincide. On the two
seven-vertex circles the centered reflection count f is 9 in
both, but the fixed quotient counts are 9 and 3 because their
multipliers differ.

## 3. The cost of a second orbit or of adding a fixed exterior

Define \(h_p\) as the least H among the p-vertex circulants.
It is the least H of any tournament with a prime-p action:
restrict to one p-orbit and use induced insertion.
Also define
\[
w_p=\min_{U\ \text{p-vertex circulant}}\bigl(H(U)+P_2(U)\bigr),
\]
where \(P_2\) counts covers by two ordered paths with empties allowed.
For a **strong** tournament with an order-p automorphism and
more than p vertices, there are two alternatives.

1. There is one moving orbit U, so every fixed vertex has uniform
   contacts to it. Contracting U gives a strong tournament, and
   its vertex for U lies in a directed triangle (otherwise all
   its in-neighbors dominate its out-neighbors, violating strongness).
   Uncontracting those three parts gives an induced \(C_3[U,1,1]\).
   One visit to U contributes \(3H(U)\); two visits contribute
   \(P_2(U)-2H(U)\), by removing the two empty placements.
   Hence the full count is at least \(w_p\), and one such triangle
   wrapper attains it.
2. There are at least two moving p-orbits U,V. In their union,
   consider the words that cover one orbit fully then the other.
   If the number of arcs from U to V is \(p k\), translations
   make each start and end equally frequent in the Hamiltonian
   words of each orbit, so the two orders contribute
   \[
   k H(U)H(V)/p,\qquad (p-k)H(U)H(V)/p.
   \]
   Their sum is exactly \(H(U)H(V)\), regardless of the contacts.
   Thus the count is at least \(h_p^2\) even before counting
   interleaving paths.

Consequently the least strong extension cost is exactly \(w_p\)
as soon as \(w_p\le h_p^2\). This exact reduction does not assume
that every large action is affine on the whole vertex set;
the affine chart is used only on each orbit. For the small primes:

| p | \(h_p\) | Least H of a **larger strong** p-symmetric tournament |
|---:|---:|---:|
| 3 | 3 | 15 |
| 5 | 15 | 135 |
| 7 | 175 | 2163 |
| 11 | 92411 | 1848759 |
| 13 | 3669497 | 87654177 |

For 5,7,11,13 the finite step-set searches give \(w_p\le h_p^2\);
to compute \(P_2\) sum \(H(U[S])H(U[V\setminus S])\) over subsets
with empty count 1. For p=3 the one-orbit wrapper gives 15,
and two moving orbits have at least six vertices: the strong
six-vertex bound is also 15.

In particular the only seven-vertex possibilities carrying a
7-cycle are the two circle classes with counts **175 and 189**.
They have \(P_2\) respectively 1988 and 2016; the next possible
strong 7-symmetric height has minimum **2163**.

**Corollary.** Every realized count \(7q\) with q prime and
\(q\le307\) has a trivial automorphism group (q=2 and3 are
excluded counts). Indeed there is only one nontrivial strong
component: factoring out any other one would leave a forbidden
factor 7. A 7-symmetry is excluded because \(7q<2163\) and
neither 175 nor 189 is seven times a prime. For \(q>15\)
a q-symmetry would already force \(H\ge q(q-1)/2>7q\).
For q=11,13 use the \(h_q\) bounds above; for q=5 the orbit
alone has 15 and any larger strong action has at least 135.
The q=7 case is already excluded by the 7-action bound.
This does not assert symmetry appears at the next prime or
that all \(7q\) are attainable.

Replay: node replay.cjs checks the p≤13 circulant packets
and reflection counts, as well as sample prime-degree
isomorphism counts from the divisor formula.
