# A shifted threshold for absolute marked scores, and what F_1 forgets

## Field-with-one-element dictionary

There is no ordinary field of cardinality one (0 would equal 1).
One useful model uses the pointed multiplicative monoid {0,1},
where 0 is absorbing and 1 is the identity. An affine monoid
M base-extends to Z[M] with its absorbing zero identified with
ring zero, so {0,1} base-extends to Z. Finite pointed sets model
free coordinate objects here; automorphisms permute the nonbase
points. Over an ordinary field q the automorphisms preserving
the coordinate lines are monomial matrices, with permutation
quotient S_n. The normalized GL_n(F_q) size
|GL_n(F_q)|/(q-1)^n = q^binom(n,2) product_(j=1..n)[j]_q
specializes to n! at q=1. Projective coordinate counts similarly
give [n]_q -> n. These are polynomial specializations and
combinatorial shadows, not limits of actual finite fields.
Deitmar monoid schemes and Lorscheid blueprints are different
settings: blueprints can record selected additive relations
and support the Tits/Weyl comparison. See
[Deitmar versus Toën–Vaquié](https://arxiv.org/abs/1005.0287) and
[Lorscheid, Tits–Weyl models](https://arxiv.org/abs/1201.1324).

For Hamiltonian counts a witness is an ordering together with
all consecutive adjacency tests. Products of indicator bits
test the edges; a sum over permutations counts the witnesses.
Forgetting addition retains pieces of the carrier but does not
turn that sum into a reachability or counting theorem. Likewise
the signs on an edit and the positive summand budget are real
data. This is why the F_1 analogy is a useful design rule
(underlying coordinates versus arithmetic) rather than a proof
that one can shift an unsolved spectrum to start at a later number.

## An absolute-start theorem on the dial's own statistic

**PROVED.** Every integer N >= 59022717156438225283 is the
absolute marked cubic score of the source of a simultaneous
four-arc move with target score N+1 and the same total number
of directed triangles. The readout is sum Theta(1+d^+) over
marked vertices, with Theta(x)=(x^3-x)/6. This is not a
Hamiltonian-path count, and the number of marks is not fixed
at five.

Start with the [63-vertex dial family](../grh_shared_reservoir_products_20261203/README.md)
on 19B-13 vertices with gains q=0,...,B^4-1. Add one final
four-mark group of parameters (1,1,1), using the same
transits and calibrators. The board now has 19B-9 vertices.
Keep this final group unused for the source. After dialing q,
flipping its four arcs produces gain one with no carry,
including when all four digits of q are full. Thus at this B
all absolute starts in [H(B),H(B)+B^4-1] work.

For G=4(B-1)+1 groups and zero-based group index i, the
initial outdegree-plus-one scores in the group are
x, x+r+t, x+r+s, x+t+s with x=4+4(G-1-i).
There are B-1 of each triple
(1,1,1),(B,1,1),(B,B,1),(B,B,B), in that order, then the
reserved (1,1,1). Summing the cubic scores gives the quartic

    H(B)=115+13600 binom(B-1,1)+83280 binom(B-1,2)
            +140760 binom(B-1,3)+71248 binom(B-1,4).

Indeed the cubics are in i and B and the block sums have
degree at most four, so this Newton formula follows from
the five evaluations checked in check.js. Let
F(B)=B^4+H(B)-H(B+1). Its Newton coefficients beginning
at B=11875 are
(680555620793,1675145269983,846333002,213788,24),
all positive, so the start intervals overlap (or touch
with no omitted integer) thereafter. Evaluating H(11875)
gives the claimed bound. F(11874)<0, so the immediately
preceding pair of intervals does have a gap in this
specific construction. This does not show the bound is
optimal across all constructions. The four reversals are
simultaneous; intermediate triangle counts are not claimed
constant. Also, neighboring source witnesses need not be
the same as the target states of the preceding witnesses,
so this is a successor cover, not an asserted single walk.

The original 63-vertex board (B=4) is an isolated relative
0..255 dial. The reserved group needs four additional marks.
The digit recursion D_(k+1)=D_k+B^k{0,...,B-1} is exactly
self-repeating on the addresses. Neither this recursion
nor the number 63 implies that the Chan–Pak spectrum can
be repeated at larger scales.

## What transfers to Pollock and Chan–Pak

For an additive problem the fixed part of a witness translates
the residual set. If every residual in [L,U] consumes at most
four tetrahedra, a single tetrahedral anchor a supports
five-term successors at all starts in a+[L,U-1]. Covering
gaps between shifted intervals, without raising the five-term
budget, is a concrete Pollock strategy. Our marked theorem has
four changing positions but growing many fixed positions, not
a single fixed tetrahedral singleton. This is the unresolved
budget difference, not a Pollock solution.

For tournament Hamiltonian paths an ordinal sum multiplies
the counts: each path is a concatenation of the paths in its
blocks. A common, unchanged padding block of count q cannot
absorb a residual for endpoints H and H+2 when H is odd:
q divides gcd(H,H+2)=1. This rules out the exact analogue of
a nontrivial additive anchor by ordinary join. It leaves open
a genuinely additive endpoint gadget, or a switching interface
that does not force a common multiplier. [The Chan–Pak
formulation](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17)
does not follow from ability to dial score gains.

For a concrete local Hamiltonian control around 63, use the
8-vertex tournament with outgoing bit masks
(102,252,248,241,225,192,128,1). If e=(0,4) and f=(0,3)
are reversed, the no/only-e/only-f/both square has
Hamiltonian counts 63,61,69,65, respectively. The count
of 63 is real; the interaction is -2 so even this little
square does not behave like independent additive digits.
The orbit of integers 7,21,63 under multiplication by 3
is a different invariant from a 63-vertex score dial.

The finite square-sum check finds paths at 15,16,17,23
and all 25..32, and its first cycle at 32. The known
all-later path and cycle theorems are described by
[Berlekamp and Guy](https://cms.math.ca/wp-content/uploads/2020/09/CRUXv46n8.pdf#page=5).
This is a model for the logical shape of a threshold
theorem: early sporadic successes, then a uniform
extension. Its early integers are still there, just as
integers below H(11875) are not removed by the overlap
argument.

Replay: node check.js.
