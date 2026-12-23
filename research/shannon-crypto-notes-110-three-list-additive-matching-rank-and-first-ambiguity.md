# Three-list additive matching: exact rank and first ambiguity size

Source [000110](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000110-quantum-secure-luby-rackoff/README.md) motivates the abstract problem of recovering partners from a third relational list. Here we study only finite additive combinatorics, not cipher databases or a security technique.

Choose a_i,b_i independently uniformly in F_q, i=1,...,n; put c_i=a_i+b_i. Retain the three lists without their original partner assignments. A proposed rematching corresponds to permutations π,σ satisfying
    a_i+b_(π(i))=a_(σ(i))+b_(σ(i)) for every i.
For fixed π,σ these equations have rank exactly n−o(π,σ), where o is number of orbits of the subgroup <π,σ> on [n]. Thus their probability under the independent model is q^(−n+o).
Proof: a vector of coefficients v_i lies in the left nullspace iff v equals its permuted vector under σ (from a columns) and under π versus σ (from b columns). Combining gives v constant on every joint orbit, and any orbit-constant vector is a left nullvector. Rank follows over every field, including characteristic two.

## Distinct lists: the first ambiguity is genuinely three-way
Condition on all a_i distinct, all b_i distinct, all c_i distinct, denoted D. If π(i)=i then distinct c forces σ(i)=i; if σ(i)=i distinct b forces π(i)=i; if π(i)=σ(i) distinct a forces σ(i)=i. Consequently every nontrivial joint orbit has size at least three (on a two-element orbit the only permutations are identity and swap, so at least one prohibited equality occurs).
On a three-element orbit π and σ have to be the two opposite 3-cycles, in either order. These are realizable with all three lists distinct: for π=(123), σ=(132), set a1=t, a2=t+b1−b3, a3=t+b2−b3; for distinct b1,b2,b3 the a and c lists are distinct, and these choices satisfy all equations. No extra equality is forced, even in small characteristic where three distinct values exist.

For fixed n and q→∞, uniformly in field characteristic,
    P(nontrivial rematching | D)=2 binom(n,3) q^(−2)+O_n(q^(−3)).
Indeed each of the 2 binom(n,3) rank-two events has probability q^−2. Intersect with D: any undesired within-list equality is either confined to the triple, where the explicit parameterization shows it is not an identity, or involves a free outside coordinate. So the discarded portion is O_n(q^−3). Any other candidate has rank≥3, hence total O_n(q^−3) by the finite union bound. Distinct rank-two events intersect in rank≥3: if the supports differ, a variable on one support absent from the other occurs nontrivially in the former row space, so row spaces differ; for opposite orientations on the same triple their row spaces also differ, as the preceding parameterization does not satisfy the reverse equations identically (take b1=b3=0,b2=1 to check nonidentity). Thus inclusion-exclusion gives the leading term, and P(D)=1−O_n(q^−1) does not change it. This is a true asymptotic for fixed list length, not a uniform growing-length assertion.

For n=2 distinct lists always determine the pairing. At n=3 both alternative directions are possible locally, giving the first closed partner ambiguity; on longer supports, each connected nontrivial joint orbit of size k costs exactly k−1 independent additive equations before distinctness conditioning. This supplies a sharp combinatorial information distinction between a pair of lists and a third relational mark.

## Archive roots
- [collatz-deferred-square-pair-not-on-the-534-face.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-deferred-square-pair-not-on-the-534-face.md)
- [balanced-matching-refresh-and-lucas-parity.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-matching-refresh-and-lucas-parity.md)
- [cubic-companion-score-parity-perfect-matching-quotient.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-companion-score-parity-perfect-matching-quotient.md)
The deferred Collatz square-pair price does not move the old relaxed face, emphasizing a marked common witness. Balanced slab matching refresh retains exact partner contrasts and removes odd modes. Cubic companion score parity and the three perfect matchings give an explicit tetrahedral partner dictionary. Peer named-pair nine-clock result shows one contrast can preserve the entire nonuniform return bias; here the smallest invisible partner rearrangement is exactly a third-order cycle, at a probability with leading coefficient 2 binom(n,3). This is a finite list problem and not an arithmetic convergence or security theorem.
