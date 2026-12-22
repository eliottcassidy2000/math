# Quantified sealing with compressed prefix predicates
2026-12-22. Extend [quantified positive equality elimination](https://github.com/eliottcassidy2000/math/commit/cc026abfd805aa8ba266b6783c2f504935556e50) and [Q's arbitrary-depth explicit-digit theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797964913232529). There is a stronger compressed variant that avoids expanding a long word into all its digits when earlier choices quantify a whole block.

## Binary clauses over prefix balls
For each variable x let its nonempty finite domain D_x consist of all radix-p words of specified length L_x, viewed low digits first. A literal is a membership condition x∈B, where B is a prefix ball specified by residue r modulo p^j (0≤j≤L_x). The full domain is the length-zero prefix. Distinct prefix balls are either disjoint or nested. Allow arbitrary quantification over the individual *whole word variables*, in any prefix order, followed by a conjunction of clauses of at most two positive prefix-ball membership literals.

**Theorem.** The decision problem belongs to P in the number of named prefix tests, variables, and encoding bit lengths of moduli, residues, and lengths. In particular it does not depend on the cardinality p^{L_x} of the domain or on enumerating every individual digit when lengths are compressed. This is an exact finite quantifier elimination procedure, not a set-theoretic absoluteness theorem.

### Elimination
For the innermost x, intersect all clauses involving only x. Each is a union of at most two prefix balls. The allowed set A is a union of at most two disjoint prefix balls (or the full domain or empty). Proof: the intersection of two unions of at most two disjoint sets from a laminar family is another union of at most two disjoint family members. If a ball in one union intersects two disjoint balls of the other it contains both; otherwise each contributes at most one intersection. This simple representation is closed under repeated intersections.

Mixed clauses have the form (x∈B_i) OR L_i, where L_i is one literal on another variable or a constant. Eliminate an existential x by:
- rejecting if A is empty;
- requiring L_i whenever A∩B_i is empty;
- adding L_i OR L_j whenever B_i∩B_j is empty.
These conditions are necessary. They are also sufficient: the active B_i (those whose L_i are false) must intersect A and pairwise intersect. In a laminar family the active balls are nested, and their smallest member intersects A. Choose x in that intersection; when there are no active demands choose any x∈A. Thus the projection is exact and remains binary positive membership-CNF.

For universal x, first reject unless A=D_x. Every mixed clause with a proper ball B_i requires L_i, since some x falls outside that ball; a full-domain ball makes its clause tautological. This is exact and preserves the grammar.

No new literal is created on a remaining variable, so the number of distinct unary/binary clauses is bounded quadratically by the original number of named literal tests. Each intersection/nesting/fullness test is just comparing initial radix prefixes; it can be done in time polynomial in the representation (for an enormous j, if p^j exceeds both stored residues, reduce comparison to equality rather than materializing the power). Repeat the eliminations.

## Transport connection and limits
In a varying-precision graph, compress a maximal chain of nested component nodes with no branching into one word variable. Quantifying that entire word at one stage preserves exactly its dependencies; one should not compress across distinct alternating quantifier blocks, because it changes who observes what. A zero test for a marked site is a conjunction of prescribed prefix tests across its inheritance path; pairwise zero-demand clauses from width-four majority distribute into pairs of membership tests. When those tests fall inside the same compressed word, they remain laminar prefix predicates, not arbitrary bit patterns. Thus this wider formulation retains polynomial complexity under coarse/fine adaptive whole-block quantification as long as the order and domains actually satisfy the stated model. Arbitrary non-prefix subset constraints need not have the Helly property, and width-five permits the previous PSPACE-hard binary digit model.

The structural difference is useful for absolute shtuka and the source paper: an actual end extension freezes a *prefix*, not an arbitrary selection of bits from an unstructured global object. In a laminar prefix grammar, pairwise compatibility forces nested active demands, so surjectivity of the combined decoder is a finite computable relation even at enormous radix depth. For more general comparison geometries one must verify this property, not assume compactness has supplied it.
