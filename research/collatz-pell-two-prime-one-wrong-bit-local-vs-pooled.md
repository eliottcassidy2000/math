# One wrong bit in the Cartesian two-prime Pell relay

For the [two-prime payload model](https://github.com/eliottcassidy2000/math/blob/e85b4d2273ee59ed0bcbbd2965c2c501db8cc550/research/littlewood-collatz-pell-two-prime-local-payload-sharp-bits.md), the named raw alphabets have cardinalities M=3281302 and N=37643, and every pair is realized. There is one adversarial bit flip, not a wrong whole prime report. The fixed local budget is exactly **47 bits**, pooled is exactly **43**, and local feedback needs **43 or 44**. This leaves the last adaptive bit open.

## Fixed local and pooled packets

On fixed local queries the code is a Cartesian product. Vary either factor alone: the corresponding code must have binary distance ≥3. Sphere packing rules out 26 bits for M, since 27M>2^26, and 19 for N, since 20N>2^19. For M a 27-bit linear code of dimension 22 is obtained with a parity matrix having 27 distinct nonzero 5-bit columns, including a basis. For N, [Laaksonen and Östergård's length-20 distance-three code](https://arxiv.org/abs/1604.06022) has 40960 words, enough to assign all 37643 addresses. Thus 27+20=47 is exact. The nonlinear small-side code matters: the elementary shortened Hamming construction with 20 coordinates only gives 32768 words.

If both addresses may enter an encoder, MN=123518051186. Packing rules out 42 bits because 43MN>2^42; a 43-bit parity matrix with 43 distinct nonzero columns in dimension six gives 2^37 codewords, enough for MN. Thus 43 is exact and the fixed local penalty is four bits, compared to one in the clean model.

## Feedback upper bound 44

Ask for the large alphabet's 22-bit binary index and its parity, 23 local questions. If this packet is valid and even, no bit anywhere in that packet changed: one flip cannot preserve parity. Now ask the other reader for its 20-bit protected word. The total on this branch is 43.

If the first packet is odd, the one lie is already spent. There are at most 23 valid one-bit neighbors of the received packet, so at most five further large-reader predicates identify the index, and then 16 clean bits identify the small address. This branch costs at most 44. A valid even word outside the chosen index set cannot occur. The upper bound does not require the first prime to see the other prime's address; only the decoder decides what to ask next.

## Adaptive lower bound 43

In a deterministic binary protocol of maximum depth n, pad leaves to depth n. For each secret pair there are n+1 distinct transcripts obtained by no flip or a flip at one chosen time: the earliest flipped coordinate is the first point at which its transcript differs from the all-truthful route for that secret. Correctness makes these sets disjoint across secrets, even with adaptive selection of local questions. Therefore (n+1)MN≤2^n, excluding n≤42. The argument applies even without the local restriction, so it does not decide whether an adaptive local reader can match the pooled optimum.

The separate-sphere argument here differs from the [odd-cycle payload repair](https://github.com/eliottcassidy2000/abstract-structures/blob/486acd768034b6b7b93329fd8a1a4ed4a4c01258/abstract-concepts/odd-cycle-hamming-payload-sharp-fault-budget.md), where a trusted first answer leaves only edges of a comparison graph to protect. Here every raw address in a factor is a possible rival once the other factor is fixed. The [three-prime fault banks](https://github.com/eliottcassidy2000/math/blob/81c9e24d100147f30298bc413c47ba2c0b3f6d85/research/collatz-pell-third-disjoint-relay-bank-order-four-q.md) instead protect whole reports.
