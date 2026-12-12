# Darby shared-base gluing: at the isolated optimum, link bits recover the spokes

The [isolated cone theorem](https://github.com/eliottcassidy2000/math/commit/aba26d3fe2672a4e3d3db45595bb9f6835afa6d5) solves the one-cone optimization. [Fermat's one-edge overlap](https://github.com/eliottcassidy2000/math/commit/5dad1ff3dc4daa14f7ea00e58eafc9e8e639084d) shows why just matching the palette-size regime does not glue a spoke to a link. This note handles a different interface: shared links of a common shift base determine the entire spoke section in the ordered-tag optimum. The proof only assumes the particular optimal tag laws, not a classification of all optimal laws.

## Marked recovery and its finite error

For i<j let X_ij indicate omission of a spoke. Write B_ijk for the physical retention bit of the base edge between (i,j) and (j,k). Triangle-freeness implies B_ijk≤X_ij∨X_jk. The greedy isolated reader takes equality.

Suppose the marginal spoke law for each apex is the optimal mixture of equal i.i.d. ordered-tag palettes, with 3 and 4 tags and respective weights 27/43 and 16/43. It need not be the same regime or have the same tags at the two apices; any coupling is allowed. Conditional on its regime q and on the tags at i,j, if X_ij=0 then the event that X_jk=1 at all R fresh later indices k has probability at most (1−1/q)^R≤(3/4)^R. This uses only independence of fresh tags *within* each marginal. If X_ij=1 every greedy link bit is 1. Hence from shared physical bits the decoder is
   
    Xhat_ij = min_{k in the R probes} B_ijk.

Let δ be a lower-bound loss from 28/43 for each physical base edge relative to the optimal marginal. For each of the R edges, the greedy bit has expectation 28/43, so the probability of an actual missed eligible link is at most δ, without any independence assumption on misses. By a union bound,

    P(Xhat_ij ≠ X_ij) ≤ (3/4)^R + Rδ.

For two apices with the same R physical link edges and the same indexing on those edges, the two decoders agree literally, giving

    P(X_ij^A ≠ X_ij^A′) ≤ 2(3/4)^R + 2Rδ.

With exact optima and infinitely many future probes, every shared spoke omission agrees almost surely. The same conclusion follows on fixed indexed pairs from a sequence of finite boards with R tending to infinity and Rδ tending to zero. Neither claim requires observing the tag probabilities nor jointly sampling the two regimes by hand. In an infinite common shift base the whole tag count regime must then agree: under a q-tag reader the set of limiting outgoing omission rates at its marked indices is almost surely exactly {0,1/q,…,(q−1)/q}. The common base alone thus reconstructs q. A one-edge coincidence has no comparable implication.

Replication sanity checks: one probe alone does not determine a spoke, since inputs (0,1) and (1,0) give the same link bit. Positive saturation also matters: if an abstract array has all later omissions 1 at the pivot, every greedy read is 1 regardless of the distinguished incoming spoke. The bound uses the fact that a pivot always has a chance at least 1/4 of meeting a later same-tag label.

## Actual role-changing edges already exist

In the [actual forward-link lift](https://github.com/eliottcassidy2000/math/commit/79cf82f3a0a3286914ecde7bdc85496041e44c84), for i<j<k the link B_(i,j)—B_(j,k) of the outer apex cone is a forward spoke from B_(i,j). Thus the role change already occurs in actual Darby, not just in a model. What still needs a realization is an arbitrarily large second shift base whose *shared edges* enter the new cone in assigned roles. These are separate requirements: adjoining an adjacent second apex over an entire common shift base is impossible, because any one shared base edge there would give K4, excluded by the [forward-gap argument](https://github.com/eliottcassidy2000/math/commit/c40356573cfd7a5a58d843e6a64e5dc55958972e).

So two distinct overlap mechanisms should not be conflated. Shared base links can force equality of whole sections; spoke–link overlaps require comparing different functions of those sections. A complete obstruction would need an actual mixed overlap that makes these requirements incompatible, or a construction that satisfies them together. No global palette or ordinal partition claim follows here.

## Replay receipt

Exact claim: the marked decoder and its error bound for the three/four-tag marginal law. Load-bearing input: conditional chance at least 1/4 of a zero in each fresh greedy spoke, plus the monotonicity of physical base retention. Failure test: let every onward omission at this pivot be 1, dropping the conditional fresh-tag hypothesis; then both incoming bits have indistinguishable readouts at every depth. This is the same separation of admissible differences from full state that makes the [dice-tournament compression](https://github.com/eliottcassidy2000/math/commit/b11e2208d90f304f496b9858b96baee7b69f5dc2) possible, here with an explicit exponential error rather than exact finite injectivity.
