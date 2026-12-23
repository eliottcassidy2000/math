# Swap-orbit broadcast is exactly vector-linearly optimal for heterogeneous label alphabets

Cycle 000165 (206/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000165-ram-nondeterministic-linear-time) on writer/reader labels and opening tex/idea.tex describing the records. This is a standalone finite side-information index coding theorem, not a word-RAM complexity or certificate-verification improvement.

Fix k>=1 alphabets A_i of sizes q_i>=2. There is one independent message m_(u,v) for each ordered pair of strings with u_i != v_i in all coordinates. Let receiver v know every message whose writer u' shares at least one coordinate with v, regardless of its destination, and demand every message addressed to v. Number of messages M=prod_i q_i(q_i-1). Then the exact optimal scalar linear broadcast length, over every field, is

    M/2^k = prod_i binom(q_i,2).

The same normalized optimum holds for vector linear broadcasts of arbitrary equal-length independent messages, even with nonlinear decoding. Moreover a single XOR can serve at most 2^k such unknown demands by pairwise cancellation, and this number is attained. This sharpens the source's swap-orbit construction in this isolated symmetric model; no conclusion is claimed about all the source's recursive certificate layers.

## Explicit optimum

Divide messages into orbits by the unordered pair {u_i,v_i} in every coordinate. Each orbit has 2^k messages, one per choice of orientation for each pair. Broadcast the sum (XOR in characteristic two) of all messages in each orbit. For any desired message (u,v), every OTHER message of its orbit has at least one swapped coordinate, so its writer equals v there and that receiver already knows it. All undesired terms cancel. Exactly prod binom(q_i,2) orbit sums suffice, independently for each component of vector messages.

## Rank certificate against any linear coding

Choose pairwise distinct scalar labels a_i(s) for symbols of A_i in a sufficiently large extension of the message field (passing to an extension preserves all fitting-matrix ranks). Index rows and columns by demanded messages. Define

    D_( (u,v),(u',v') ) = prod_i (a_i(u'_i)-a_i(v_i)).

Its diagonal is nonzero; its entry vanishes whenever receiver v knows the column message. Expanding by choosing one of the two terms in each factor writes D as a sum of 2^k rank-one matrices, so rank D<=2^k.

Suppose the linear broadcast uses L scalars. Each desired scalar is determined from the broadcast and that receiver's known coordinates. Even if the decoder is nonlinear, its target is linear and the encoder plus known coordinates is linear; the target annihilates their joint kernel, so lies in their row span. Subtract the known-coordinate contribution. The resulting linear combination of broadcast rows has coefficient 1 at the desired message and zero coefficients at every other unknown message. Collect these rows in a fitting matrix R, with rank<=L. Its Hadamard entrywise product R∘D is nonsingular diagonal, since all offdiagonal nonzero entries of R occur on known coordinates. Expanding the two matrices into rank-one sums gives

    M=rank(R∘D)<=rank(R)rank(D)<=L·2^k.

This proves the matching lower bound. For vector messages of length h, make one row per desired coordinate, and replace D by D tensor the h×h all-one matrix. Its rank is unchanged, the product with the fitting matrix is still diagonal (other coordinates of a demanded message have zero coefficients), and the diagonal size is Mh. Thus L/h>=M/2^k. The scalar proof does not assume messages themselves have distinct values and the vector proof handles arbitrary nonlinear decoders of a linear broadcast.

For the separate one-XOR assertion, any collection of distinct demands mutually cancellable must have the corresponding D submatrix diagonal, hence cardinality at most rank D<=2^k. Swap orbits attain it. Arbitrary nonlinear encoding, or unequal-length / missing messages, is not classified by this theorem. In an incomplete bank the same proof gives ceil(M_present/2^k) scalar lower bound but not necessarily equality.

## Named grid and verification

At k=3 equal alphabet q, optimum (q(q-1)/2)^3. With binary alphabets this is one sum for eight messages, independent of receiver count. At heterogeneous (2,3,4), 144 messages need precisely eighteen sums and at (3,3,3), 216 need twenty-seven. This is the three-axis pair-of-pairs cube, with each orientation bit deciding which of a fixed unordered pair belongs to the writer. It is not an assumption that all messages in a real computation have equal length.

Construct the actual difference matrix over F101 and row-reduce for alphabets (2,2,2),(3,3),(2,3,4),(3,3,3): ranks 8,4,8,8 exactly. Enumerate their full orbit membership and mutual receiver cancellation: 56,108,1008,1512 directed pairs checked. The proof covers all fields (via extension if needed), k, and alphabet sizes.

## Archive crosswalk

* [Routed tournament observer with conditional side information](https://github.com/eliottcassidy2000/math/commit/53806920d5bf67e3e1bad9826c9f17dc972029dd) prices a missing perspective only when named. Here every missing writer perspective is exactly one orbit term and the rank certificate prices all joint deliveries simultaneously.
* [Two-sheet Golay short-error side trits](https://github.com/eliottcassidy2000/math/commit/aa92c419c156422d869d48756ddb21155ceee328) establishes a shared-versus-separate side information cost. The present product-difference rank handles a different finite observer with one XOR useful to many readers; no transfer to nonlinear Golay decoding is asserted.
* [Broadcast optimum via one randomized matching minor](https://github.com/eliottcassidy2000/abstract-structures/commit/a2868ebdaa8515acb0f4840a51e3604de084dbda) uses a named nonzero minor instead of preserving every matching. Our universal diagonal Hadamard product is an exact rank witness independent of any randomization.
* Peer [live-color physical cut versus compatibility rank](https://github.com/eliottcassidy2000/math/commit/c92e3239dbb22911f686ff0ee21681e942c13546) separates small named registers from exponential compatibility state count. The current 2^k appears as an actual product-rank cap on a matrix that kills precisely known-message entries, not as an assumed information gain from each one-bit projection.

This supplies a finite arithmetic tensor side-information dictionary: the useful low-rank observer can be the complementary unknown relation, with its physical zeros retained. It does not establish the source's general time complexity theorem or an open arithmetic conjecture.
