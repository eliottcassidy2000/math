# The minimum reflected-Pascal reports lift rigidly to any ambient width

[Gauss's odd disjoint-union reduction](https://github.com/eliottcassidy2000/math/blob/0ee1973baf8d56c3099f7652f3f236d6030daf99/research/gauss-gilbreath-reflected-pascal-disjoint-union-generator-infinite-frontier.md) and [Ellis–Sudakov, Theorem 4](https://arxiv.org/pdf/1010.4877) give the exact minimum and its two balanced blocks in the compressed variables for sufficiently large Boolean degree. Here the equality case also lifts uniquely in the sense that **only one original outside variable can carry the compressed outside block**. No hidden extra ambient variables occur at equality.

Let f be the algebraic normal form of the disagreeing reports on an equal-endpoint reflected binary strip. As in the reduction, f(a+1)=f(a), f(0)=0, and the report cost is its number of nonzero squarefree monomials. Put j=deg f and n=j+1. For every j for which the compressed 2-generator equality classification is canonical, with n≥4, any ambient minimizer at cost
```
F(n) = 2^floor(n/2) + 2^ceil(n/2) − 2
```
is exactly the indicator of a balanced complementary pair of patterns on **n named coordinates**, independently of all the other coordinates. Thus this applies for all sufficiently large j. At width 2^m with m≥n the number of distinct minimum masks (or report polynomials) is
```
binom(m,n) · binom(n,floor(n/2)) / (2 if n is even, else 1).
```
Each has exactly 2^(m−n) mismatched reflected pairs. This classifies attainments in the full original variables, not just in a compressed quotient.

## A two-cone lemma

Split a nonempty core into two nonempty disjoint parts C,D. Let H(a) be invariant under complementing the entire core and suppose its supported monomials lie in
```
A = {E : exactly one of C⊆E and D⊆E holds}.
```
Then the invariant subspace on this support has dimension one: H is zero or the polynomial whose support is exactly A.

To prove it, write H=(∏_(i∈C) a_i) F(a_D) + (∏_(i∈D) a_i) G(a_C), with neither F nor G containing its full top monomial. At C all ones and D neither all zero nor all one, the value is F(a_D). Its complement has C all zero and D not all one, so the value is zero. Thus F is supported as a function only on the two constant D patterns. The omitted top monomial says the XOR of all F values is zero; its two possible endpoint values must coincide. Likewise G is supported only on the two constant C patterns with equal endpoint values. The middle complementary patterns C all ones/D all zeros and C all zeros/D all ones force the endpoint values of F and G to match. A common zero gives H=0. A common one gives the stated support A by expansion. This proof includes singleton blocks.

## Keep the original monomials at equality

Choose any degree-j monomial; let S denote its j variables. Identify all variables outside S with a single y. The selected monomial survives, the degree is still j and complement invariance is preserved. Each original monomial sends exactly one monomial to the compressed normal form before reduction mod 2. At a minimum the compressed count is exactly the original count F(n): the compressed lower bound leaves no room for any collision, even a collision of odd multiplicity. Thus this map is injective on the original support.

The compressed balanced pattern can be written, after choosing which of the complementary input patterns to name first, with ones on C⊆S and zeros on D∪{y}, where C,D partition S. Balance and n≥4 ensure C,D both nonempty. The coefficient of y then has support precisely A from the lemma. For each nonempty subset B of the original outside variables let H_B(a) be the coefficient of the corresponding outside monomial. Consequently all H_B have support contained in A, their supports are disjoint, and their union is A.

Take a maximal outside support B among those with H_B≠0. Under complementing all variables, the outside monomial indexed by B can receive terms only from its supersets; maximality leaves only B itself. Therefore H_B is invariant under complementing the core. The two-cone lemma forces H_B to have **all** support A. Injectivity excludes all other outside supports. Moreover A contains an index of size j−1 (remove any single member from S); its original monomial has size j−1+|B|≤j. Hence |B|=1. The original polynomial is exactly the canonical two-block function using that one original outside variable, with no extras. Counting the chosen n coordinates and unordered balanced partitions gives the displayed count; the two complementary patterns each have 2^(m−n) preimages, with two addresses per reflected mismatch.

An exact audit checked the two-cone lemma by binary rank on all 25 pairs of block sizes from 1 through 5. In a six-variable lift of the (2,3) compressed pattern, direct coefficient substitution allowed 144 choices respecting degree and injectivity; exactly two remained complement-invariant, one for each choice of outside variable. The proof, not that census, covers arbitrary ambient width.

## Archive connection

The [older four-vertex reciprocity atlas](https://github.com/eliottcassidy2000/math/blob/beda7f9fc087218064f81b8b900e6c19d516c0b2/05-knowledge/results/four_vertex_pentagon_quartet_atlas_20261206/OCTAHEDRAL-RECIPROCITY.md) distinguishes an equation before and after forgetting the local signs. Here identifying variables forgets the outside labels, but at exact equality the maximal outside support and the invariant two-cone subspace recover them. The [rotated chronological observation theorem](https://github.com/eliottcassidy2000/math/blob/8cd5360fb1d2bfe7bdb3e3e2739280b1835da20d/research/ramanujan-gilbreath-rotated-seams-exact-rank-and-minimum-count.md) has a genuine nonzero observation kernel away from the sharp horizon. These two examples separate an injective equality slice from a globally noninjective observation. The theorem is about the reflected binary model only; no step controls its occurrence on consecutive primes.
