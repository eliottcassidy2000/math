# A memory-only cutoff for the cap-three Pascal cycle bank

The [exact cap-three rate formula](https://github.com/eliottcassidy2000/math/blob/41b5676fe93573ec3da659d5763350f5f487e09d/research/erdos-gilbreath-periodic-gate-sharp-boundary-cap.md) supplies the dyadic witness; the [finite-memory exponent theorem](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-gilbreath-cap-three-exact-finite-memory-exponent.md) reduces the rate, even with arbitrary height backgrounds, to the zero cycle and periodic Pascal masks w_j(i)=binom(i,j) mod 2. [Weil's memory-two calculation](https://github.com/eliottcassidy2000/math/blob/09dd03dadcc200f6c10b7d6569d4eb938aef6394/research/weil-gilbreath-order-two-markov-forbidden-optimal-cycle.md) is one explicit instance. Here the cutoff requires no transition-probability margin: for memory m≥1, write B₀ for the least power of two ≥m. **Only masks of period at most 2B₀ need to be tested.** As before assume positive transitions; the proof of the cutoff itself is a cycle-weight identity.

Let a(w) be the cyclic mean log transition probability with memory m. For j≥1 write j=B+j₀ with B its highest bit and 0≤j₀<B. Lucas's rule gives the 2B-period as a B-zero block followed by B letters of the repeated lower word w_(j₀). That smaller period divides B. If B≥m, the two joins carry all deviation from averaging the two separate cyclic scores:

    a(w_j) = (a(0)+a(w_(j₀)))/2 + D(j₀,m)/(2B).

To see that D is independent of B for every dyadic B≥m with j₀<B, compare each block to its own cyclic history. At a join only the first m letters can see the other block. Their corrected inputs are determined by the first and last m letters of the two periodic words, which do not depend on the number of whole lower periods in the block (the phase of the beginning and end is fixed).

If j₀≥m, the lower word starts with at least m zeros, since binom(i,j₀)=0 for 0≤i<j₀. Inserting the B zero letters immediately before that prefix leaves all nonzero-history transitions unchanged in total: the first m zeros of the inserted block take the old cyclic histories from the end of the lower word, and the rest are charged at the all-zero history. Therefore D=0. In this case the joined cycle cannot beat both the zero tape and the smaller mask.

If j₀<m and B≥B₀, then j₀<B₀. For D>0 the best choice of B is B₀, and for D≤0 the joined cycle cannot beat both separate cycles. Consequently every mask with B>B₀ is dominated either by the zero tape, by a strictly smaller mask, or by B₀+j₀<2B₀. Induction closes the cutoff. For memory two this leaves the zero tape, the constant one tape, the alternating mask, and the two masks of least period four.

This separates the finite-state resource (the memory of the source) from the unbounded Pascal-depth witnesses. It is not a model for prime-gap probabilities.
