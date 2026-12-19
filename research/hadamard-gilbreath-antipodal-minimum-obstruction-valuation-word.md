# Every shortest missing-label obstruction is a valuation word

Follow the [antipodal pair lift](erdos-gilbreath-antipodal-dyadic-pair-lift.md). Starting pair difference is fixed at Z, and we ask for a coarse tape that cannot be lifted after deleting the top label 2Z. Project each starting antipodal pair onto its residue modulo Z and translate the forbidden residue to zero. Each coarse height z then gives the two steps ±z modulo Z. A walk on this quotient lifts precisely to an antipodal pair walk avoiding the top label; the two elements of each antipodal pair have the same projection. This theorem is about integer tape lifting, not primes.

Let Z=2^k. The shortest ordinary coarse tape that obstructs *all* starting residues has length Z−1. More strongly, a word (z_1,...,z_(Z−1)) is shortest and obstructs all starts iff
```
v2(z_i) = k−1−v2(i),   1≤i<Z.
```
The letters are allowed heights in [0,Z], with the trivial steps 0 and Z never used in a shortest word. Equivalently, read the usual 2-adic ruler in reverse valuation order. The unsigned magnitudes are constrained by valuation, not forced individually.

## Proof

After i−1 steps let S be the possible current residues, and B its complement. The next set is (S+z)∪(S−z) minus {0}. Its cardinality can decrease by at most one; since the starting set has size Z−1, every move of a shortest word must lose exactly one. Equivalently, the two translates coincide and include zero before the deletion. In the complement that means B+2z=B and z∉B, with the new complement B'=(B+z)∪{0}. Before step i the complement has size i, so invariance under +2z forces the order of 2z modulo Z to divide i. In particular v2(z)≥k−1−v2(i).

All steps before the midpoint i=Z/2 must therefore be even, so the complement stays in the even subgroup. Immediately before that midpoint it is exactly the whole even subgroup by its size. The midpoint step must be odd, otherwise z∈B. It moves the whole even complement to the odd coset and inserts zero. All later steps are again even by the same order bound. The odd coset is then fixed as a set; on the even coset we have exactly the smaller problem, after dividing heights and positions by two. This proves the equality of valuations by induction. Conversely two independently chosen optimal half-words, doubled, can be joined by any odd step. The first exhausts the even subgroup, the middle moves the surviving candidates into it, and the second exhausts it. The base Z=2 is the single step 1, and Z=1 has an empty obstruction because no starts exist.

The count of distinct numeric height words is T_k=2^(k−1) T_(k−1)^2, hence T_k=2^(2^k−k−1). If we identify z with Z−z as a transition rather than a numeric height, the count is 2^(2^(k−1)−k) for k≥1: each non-self-inverse letter has a second representative, and there are exactly 2^(k−1) self-inverse letters. At Z=8 there are 16 numeric words with valuation pattern (2,1,2,0,2,1,2); at Z=16 there are 2048. The earliest possible obstruction is therefore a rigid dyadic pattern even though the individual legal heights need not match. For non-powers of two the odd-divisor invariant from the prior lift still gives a survivor on every finite tape.
