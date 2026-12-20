# Every dyadic carry word is a scaled Rule 90 copy, and every row has an exact carry ceiling

The [reflected top carry layer](https://github.com/eliottcassidy2000/math/blob/dabc35bcf0d60bd61b898fc16f223ed8cda3894b/research/gauss-gilbreath-top-carry-reflected-rule90-copy.md) is one instance of a full address decomposition. At depth 2^k−1, use residual Pascal address (i,j) with i+j≤2^k−2. A word of carries b_0,…,b_k, with b_0=b_k=0, denotes the successive incoming/outgoing binary carries. Suppose the word has r nonempty runs of ones. Except for the removed last row of the all-zero word, its entire address fiber is a coordinatewise signed affine copy of the zero-carry Rule 90 triangle on k−2r digits, with a possibly nonuniform insertion of binary places.

## Exact fibers and row readout

At digit position t the admissible input bit-pairs (i_t,j_t) are
- 0→0: 00,01,10;
- 1→1: 11,10,01;
- 0→1: only 11;
- 1→0: only 00.

Label the k−2r straight digits in their original ascending order. Take any pair of disjoint (k−2r)-bit masks, insert their bit-pairs at those positions unchanged for 0→0 and complemented for 1→1, and insert the forced pairs at the other positions. This is reversible. In coordinates, each straight digit contributes ±2^t times its bit to each coordinate after adding a constant for every complemented or forced-one position. A whole word therefore contributes 3^(k−2r) slots. Summing words with c carry-ones and r runs gives the joint count

    binom(c−1,r−1) binom(k−c,r) 3^(k−2r),  c≥1.

The composition count chooses the run lengths and then distributes the zeros, requiring one zero between consecutive runs. The all-zero word has 3^k−2^k slots because the top excluded row consists of bitwise complements. Thus each run removes exactly two free ternary digits, irrespective of its length.

There is a second, row-preserving read. For a fixed row S=i+j and a fixed word, rises are possible only at zero bits of S and falls only at one bits of S. When these match, the fiber in that row has size 2^e, where e counts the straight positions at which S_t=1 in phase 0 or S_t=0 in phase 1. The input bit pair is then one of 01 and 10; everywhere else it is forced. This follows from S_t=i_t+j_t+b_t−2b_(t+1) and includes the two forced transition outputs. Hence the row slice of any word is an ordinary Boolean cube inside its ternary copy.

## Where each row reaches its highest valuation

For S>0 let z=v₂(S+1), the first zero bit of S, and h=floor(log₂ S), the highest one bit. Row S has maximal carry count max(0,h−z); row 0 has none. If h>z, the unique maximal word rises at z, stays high, and falls at h. Any word has no carry before that first possible rise or after that last possible fall, and any intervening transition through zero loses a carry. The continuous interval is itself legal by the bit rule above. If h≤z no rise can precede a fall, so the word is all zero.

For h>z the maximal row multiplicity is exactly

    2^( z + number of zero bits of S strictly between z and h ).

The contribution z comes from the initial string of z ones in phase 0; the remaining free bits are the interior zero bits in phase 1. The high unused bits are all zero and do not contribute. For h≤z the count is 2^popcount(S), including S=0. This yields the exact last valuation layer one can reach on any named row, not just across the triangle. It also recovers the earlier reflected whole top layer by taking z=0 and h=k−1.

The construction is on Pascal register addresses. It does not predict the fold magnitudes at those addresses or assert anything about consecutive prime adjacency.
