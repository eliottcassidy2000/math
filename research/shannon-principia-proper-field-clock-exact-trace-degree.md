# Allowing a proper orbit drops the 651-clock degree from 15 to 5

This varies the full-field assumption in [Hadamard's trace hierarchy](https://github.com/eliottcassidy2000/math/blob/1319d0c253c5814468becb4061658a3f806bb784/research/hadamard-principia-clock-count-strict-hierarchy-trace-tapes.md), using the public Principia parity-readout project as input only.

Let w_1<…<w_s be pairwise coprime widths at least two, m_i=2^(w_i)−1, P=prod_i m_i. Take the XOR of primitive trace tapes from those fields, with all primitive modes present. For s≥2 the **minimum Boolean degree with one field clock whose multiplier may have any odd order is exactly w_s**, even if arbitrary field widening is allowed. For s=1 the answer is one. The attaining merged multiplier has order precisely P, generally a proper subgroup of its ambient multiplicative group. Widths (2,3,5) give period 651 and degree five, versus fifteen in the full-orbit single clock.

## Frequency weight lower bound

On any cyclic field orbit of period Q the base field can be extended to a splitting field. A linear coordinate is a linear combination of the Frobenius monomials z^(2^t); degree d therefore only gives frequencies represented by sums of at most d powers of two mod Q. The observed tape has period P, so P|Q. For any primitive frequency of a component other than the largest one, its exponent mod Q is a nonzero multiple of Q/m_i, and hence is zero modulo m_s. A nonempty list of powers of two summing to zero modulo 2^(w_s)−1 has length at least w_s. Indeed reduce exponents mod w_s and repeatedly carry any duplicated residue to one copy of the next (cyclically); this decreases list length but never empties it. At termination a positive distinct-bit integer lies between 1 and 2^(w_s)−1, so a zero residue needs every bit. A zero-length monomial cannot produce the nonconstant target frequency. Thus d≥w_s.

## CRT packing for the upper bound

In the common field of width L=prod_i w_i take the multiplier α=prod_i λ_i, where λ_i is the primitive multiplier of component i. Its order is P. The basic frequency for component i then has exponent e_i≡1 mod m_i and ≡0 mod all the other m_h, because α^(e_i)=λ_i.

Pick any target i. Set t=max_(h≠i) w_h. Construct t slots separately in each width:
- at width h≠i, begin with the list of all w_h binary residues, whose powers sum to zero mod m_h;
- at width i, begin with the singleton exponent zero, whose power is one;
- whenever a list is too short replace one entry r by two entries r−1 mod that width. This preserves its sum and adds one slot.

One non-target width equals t, so its list still contains every residue exactly once. Combine the residues for each slot by CRT in the exponent, yielding t distinct exponents from 0 through L−1. Their powers of two sum to e_i modulo P. The resulting product of t Frobenius coordinate functions restricts on the orbit to λ_i^n. Apply the component trace (or take the Frobenius sum with its original primitive coefficient) to obtain its binary tape at degree at most t. All operations are linear at the output. More explicitly, a field-valued coordinate expression with binary value on the orbit can be made binary by composing with an F₂-linear functional taking 1 to 1, with no degree increase. XOR the components: degree at most w_s.

Consequently, for partitions of the original widths into groups, each group kept as one exact product-period clock, a singleton costs one and a group costs its maximum width. With c<s groups the optimal maximum degree is w_(s−c+1), by isolating the c−1 largest widths. This last statement is for the grouping model; it does not classify arbitrary interacting clocks with shared factors.

This is the same structural choice as keeping the named phase rather than enlarging to a full field orbit. The cyclic carry lower bound uses the old Zeckendorf/Ferrers readout lens, and the upper bound uses independent local selections glued by the signed CRT idea. The number 651 belongs to the trace tape example, not to a known Collatz orbit. No low-degree description of an actual survivor is implied.
