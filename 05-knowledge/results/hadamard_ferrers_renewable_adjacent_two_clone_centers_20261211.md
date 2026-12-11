# Renewable +2 repair preserving two physical clone responses

In the [two-clone inverse](https://github.com/eliottcassidy2000/math/blob/65e6584b10aa9e20516f2a0bed9f8e1fee31004a/05-knowledge/results/hadamard_ferrers_two_clone_inverse_reversal_product_20261211.md), even an ordinary reversal can move the absolute height without changing the response table.

Let T=2^b, b≥0, and λ=sum of 2^r over a nonempty set S of binary positions spaced at least five apart. Take the two normalized parameter triples (Q,V,z) to be

    (13λ, 11T, 11) and (11λ, 13T, 13).

The two middle words are 1011 and 1101 in binary place notation, reverse of each other; l=4. Both have the same two half-jumps A,B and mixed response J:

    A=4576λT−143λ,   B=4576λT+143T,   J=2288λT.

Their initial counts are H and H+2, and thus every one of the four counts in the first clone table is exactly two below its counterpart in the second. Explicitly,

    D=1−8|S|−143 sum_{r<s in S} 2^(s−r−4),
    H=2A+286T+D.

For single-bit λ=2^a this simplifies to 9152·2^(a+b)−286·2^a+286·2^b−7; taking a=b gives the power-of-four family 9152·4^a−7 and 9152·4^a−5. At a=b=0 the starts are 9,145 and 9,147.

## Proof of the displacement

Use the one-mark formula at the first R, in the form H=2A+D(Q)+G(U)−1 with D(q)=F(q)−2q, G(u)=F(u)−u−(u mod 2). The two suffix reads U are 352T−12 and 416T−14. The F recurrences give

    D(2q)=D(q),  D(2q+1)=D(q)−q−(q mod 2);
    G(2u)=G(u)+u+(u mod 2),  G(2u+1)=G(u).

Peeling the last five bits of the two U values gives G(11T−1)+286T−8 and G(13T−1)+286T−8; stripping the b trailing ones leaves G(10)=9 and G(12)=11 respectively. Thus the G values are 286T+1 and 286T+3.

For each of the Q words, read its separated four-bit blocks from most significant to least significant. A standalone block contributes D(11)−1=D(13)−1=−8. Reading an additional block adds the cross charge from each earlier block: its value times the new block's bit reversal times 2^(s−r−4), where s>r are the positions of the old and new block. This follows by peeling the new bits with the D recurrence; a separating zero removes the only cross-boundary parity term. Both cross products are 11·13=143. This proves the shared D formula, extending Euler's separated-copy observation from unequal to exactly equal cross products.

## Actual repair, not just two unrelated counts

On the same labeled rails, the two words differ by |S|+2 disjoint adjacent swaps of L and R: one in each Q block, one in X, and one in the four-bit suffix header (11T−1 and 13T−1 have prefixes 1010 and 1100 before the b trailing ones). Keeping the rail labels in order, each adjacent swap reverses only the arc between its two vertices. The marked R's are not touched. The same arc flips apply to all four cloned boards. The first vertex stays L and the last stays R throughout; through the apex, the entire transitive spine closes into a Hamiltonian cycle on each intermediate board. In particular the one-block family needs just three disjoint arc flips between strong witnesses.

The pairs form a sparse family; this does not yet put the center at a freely specified value. [Exact replay](https://github.com/eliottcassidy2000/math/blob/866e23b803aa99bad2948566bf552fc293c131ee/03-artifacts/scripts/hadamard_ferrers_two_clone_adjacent_centers_replay_20261211.cjs): 531 parameter pairs, counted directly from all four physical rail words on each side.
