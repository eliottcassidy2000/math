# Sharp linear broadcast rate for opposite-label swap orbits
2026-12-23, Hadamard. Finite index-coding theorem, concerning communication geometry only.

Labels are k-tuples in [q]^k. A message x_{r,s} goes from writer label r to reader label s, where r_i≠s_i for every coordinate. Reader s knows every message whose writer agrees with s in at least one coordinate and wants all messages addressed to s. Treat all messages as independent scalar symbols, or equal-length vectors over a field.

**Theorem.** The least number of scalar *linear* broadcast symbols for one symbol per ordered opposite pair is exactly
L=q^k(q−1)^k/2^k=binom(q,2)^k.
For uniform vector length b the minimum is bL. The coordinate-swap XOR construction is therefore globally linearly optimal, not merely optimal inside each swap orbit. The same lower bound applies to a largest scalar clique: at most 2^k mutually decodable messages can share one linear broadcast.

Upper bound. Coordinatewise unordered pairs {r_i,s_i} partition the message set into orbits of size 2^k. Transmit one sum per orbit. Reader s knows every other term from that orbit, since its writer has at least one coordinate equal to s after a nonempty set of swaps. Thus it obtains its own term, and does so for every demanded orbit. For vectors apply this coordinate by coordinate.

Lower bound. Work over any extension field with q distinct scalars a_1,...,a_q; a linear code over a smaller base field remains linear with identical rank over the extension. Index a matrix D by all messages, with
D_{(r,s),(r',s')}=product_i (a_{s_i}−a_{r'_i}).
The diagonal is nonzero; if reader s knows message (r',s'), the entry is zero. Expanding the product over the 2^k subsets of coordinates expresses D as a sum of 2^k outer products. Hence rank D≤2^k.

If a linear broadcast has length l, for each requested message there is a linear decoder, even if the original decoding rule is nonlinear: a coordinate uniquely determined by linear observations and known coordinates belongs to their linear span. Subtract the known-message part. The resulting decoding rows form a matrix C of rank at most l, with nonzero diagonal (normalize to 1) and zero off-diagonal entries at every unknown message. Thus C⊙D is diagonal and nonsingular, where ⊙ denotes entrywise product. The elementary rank bound rank(C⊙D)≤rank C rank D follows by expanding both matrices into sums of rank-one outer products. With M=q^k(q−1)^k messages this gives M≤l 2^k. This matches the orbit construction. For b symbols per message, repeat the rows and columns of D b times (rank unchanged); the decoder coefficient matrix must have an identity block on the requested symbols, so the same diagonal argument gives bM≤l 2^k.

The clique bound follows even without the decoding-matrix argument: whenever two messages can both decode a single shared sum, each receiver knows the other's symbol. On that clique D already restricts to a nonsingular diagonal. The 2^k bound is attained by one swap orbit, over every alphabet q≥2.

**Unequal message lengths.** The same lower bound is total number of independent scalar symbols divided by 2^k (rounded up); simply repeat rows/columns of D according to the physical lengths. This may be strictly weaker than the sum of maxima on the original swap orbits, and that orbit sum is NOT globally optimal for arbitrary lengths. Example q=3,k=2: only the messages (2,1)→(1,0) and (1,2)→(0,1) are nonempty, using alphabet {0,1,2}. They belong to different coordinate-pair orbits, but their readers each know the other's message. One XOR suffices, whereas separate orbit broadcasts cost two. This provides a precise reason to seek unequal-length cross-orbit gluing, while ruling out any linear improvement for equal lengths.

For binary length-k labels (q=2) there is just one full orbit of size 2^k, so all opposite pairs require one scalar broadcast. At k=6 this directly supplies a 64-address cache, but the comparison to an unmarked tournament metagraph would require a separate proof of its side-information structure. This is an exact single-node coding lower bound, not a proof of a stronger RAM separation or P versus NP.
