# Exact one-fault repair costs for the neutral Gilbreath parity trace

[Hardy's fixed-seam observer](https://github.com/eliottcassidy2000/math/blob/10da10d2303409391877bb63f72dd20f28d970bc/research/hardy-gilbreath-binary-tail-weight-parity-observability.md) rearranges one dyadic period of weight parities into Boolean evaluations
```
z(t)=Σ_(0≤j≤D, j subset of t) x_j,   0≤t<P=2^s .
```
Here D=L−B−1 if a prefix of B tail bits is already known, after subtracting their known contribution. The read is one binary weight parity per chosen time, fixed seam and repeated neutral appends. Waiting until the next cycle permits the same phase to be read again. One error corrupts one report, not all reports at a given phase. Cost counts reports, not elapsed appends.

Assume 0≤D≤P−2, write K=P−1−D, and let C be the least power of two ≥K. Two unit vectors at phases u,v differ by a valid trace word of weight exactly two iff
```
u ≡ v (mod C).
```
Indeed the coefficient in the inverse Boolean transform at address j is [u⊆j]+[v⊆j]. On omitted addresses j>D, complementing j gives precisely masks i<K. Equality of the two omitted-coefficient signatures is equality of the disjointness tests [u&i=0] and [v&i=0]. Their singleton masks test every bit below C; all the masks i<K only use those bits. No single unit vector is valid, since its coefficient at j=P−1 is 1. Thus the weight-two-confusion graph is precisely C disjoint cliques of size s₀=P/C; this also identifies which reports can be confused after a full-period syndrome.

## Optimal fixed and feedback repairs

If C<P, the globally optimal fixed bank costs **2P−C** reports, even allowing omitted phases and arbitrarily many repeated phases. It suffices to read every phase once, then all but one phase again in each clique: weight-two words acquire weight at least three and heavier words still have weight at least three. Conversely, if m_t is the number of reports at phase t, each clique edge {u,v} requires m_u+m_v≥3. In a clique of size s₀≥2, either every multiplicity is positive, with at most one equal to 1, or one is zero and every other is at least 3. Both cases cost at least 2s₀−1. This bound concerns fixed banks only; it does not assume the initial P phases must all be read for the lower bound.

If the protocol starts with a complete period, optimal adaptive repair uses at most **P/C−1** further reports, and that worst case is necessary under this initial-period constraint. A zero syndrome certifies no error. Otherwise the possible single faulty phases form one known clique. Since the error is spent, rereading any candidate either identifies it (value changed) or eliminates it (value unchanged). After all but one are eliminated the last candidate is known. Conversely a reread outside the clique has the same answer for every candidate; each inside it separates just one from all others. Feedback therefore cannot do better in the worst case if it begins with a complete period. When C=P the full period already corrects one error; no global fixed lower bound of P is claimed in that case.

For width 14 with the first bit known, P=16,D=12,K=3,C=4. The exact optimal fixed bank costs **28** reports; feedback after the complete 16-phase trace costs **19** in the worst case. The 24 indistinguishable phase pairs are four cliques of four. For a dyadic width with just one known bit, C=1, and feedback after a full period offers no improvement over the fixed 2P−1 reports.

The finite geometry is the same distinction as in [physical edge-bank recovery on a circular tournament](https://github.com/eliottcassidy2000/math/blob/d562cd0fb95175defae6c66c4109bf0bac1f163b/research/carousel-fixed-unanchored-triangle-budget-seven-names.md): fixed repairs must cover simultaneous confusions, whereas an observed syndrome localizes the ambiguity before feedback. Here the confusion graph is exactly a low-bit partition, not the tournament's graph. This is an observation theorem, not a control law for true prime gaps.

Replay: for all P=2,4,8,16,32,64, D=0,…,P−2, compute for each phase t the vector ([t&i=0])_(0≤i<K) and compare every unordered phase pair against its low-bit class. There were 144,399 exact pair checks.
