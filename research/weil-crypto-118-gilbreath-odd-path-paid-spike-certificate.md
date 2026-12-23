# Gilbreath odd-path certificate: paid spikes and exact interval reading

Session 118. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000118-secret-sharing-superlinear-shares/README.md). Independent difference-array mathematics.

Let D act on a nonnegative integer row by adjacent absolute differences. The parity of D is Rule90 in shifted triangular coordinates. Every odd output has a UNIQUE backward odd-parent path: at each step precisely one parent is odd. Track its odd value 2u+1, and write its even sibling as 2v. Along that named path the exact update is

u' = max(u−v, v−u−1).

## A paid-spike certificate from coarser data

For sibling values v₁,…,v_t, repeated use of u'≤max(u−v,v−1) gives

u_t ≤ max( u₀−Σv_j, max_i [v_i−1−Σ_{j>i}v_j] ).

Consequently every odd cell is certified to equal one if the initial excess u₀ is paid by cumulative v and EVERY possible sibling spike is paid by the later suffix, in the sense v_i≤1+Σ_{j>i}v_j.

This remains true with only coarse bounds u₀≤U₀ and L_i≤v_i≤U_i:
U₀≤Σ L_i, and U_i≤1+Σ_{j>i} L_j for all i.
The lower bounds may come from residues modulo odd primes (a nonzero residue forces v_i≥1); upper bounds may come from local gap caps. Large intermediate even siblings are allowed, unlike an everywhere-binary cutoff. The final output is a recovery assertion, not a claim its path never exceeded one earlier.

## Exact robust interval recursion

If at any step the uncertainty about u is all integers in [a,b] and the even sibling independently ranges over [L,U], the difference u−v ranges over every integer of [a−U,b−L]. Folding d↦d for d≥0, −d−1 otherwise maps this interval onto an integer interval. Its maximum is max(b−L,U−a−1); its minimum is zero if the input interval contains −1 or 0, otherwise the nearer folded endpoint. Iterate this rule to recover the exact possible final interval under that independent-bound model. For correlated actual prime siblings it is safely an upper envelope, not an assertion all modeled combinations occur.

## Actual consecutive-prime example, depth six

The consecutive primes 311,313,317,331,337,347,349,353 give integer half-gaps
[1,2,7,3,5,1,2].
The unique odd path of the depth-six final cell starts at 7, u₀=3. Its even siblings are [2,4,2,0,2,0], so v=[1,2,1,0,1,0]. The successive odd values are 5,1,1,1,1,1. This is not just a binary persistence example.

A much coarser certificate suffices: lower bounds L=[1,1,1,0,1,0], e.g. detect nonzero mod3, and upper caps U=[3,3,2,2,1,1]. These pass every suffix payment inequality and ΣL≥3. Thus even allowing substantially larger unknown siblings, the final value is forced to one. All prime gaps and folds independently replayed in the finite window.

## Connections and open frontier

The Rule90 parity stencil names the path, but the mod-odd multiplication-table information supplies a separate charge along that path. The suffix-payment inequalities are a genuine first-hit versus late-join distinction, just as the historical signed Collatz 9/8 rail and the Gilbreath Young staircase boundary. The Ferrers jet compiler's neighboring child sums suggest why an upper/lower paired read can be more informative than full uncolored orange-cell geometry. Peer arithmetic tensor resource bounds become a concrete six-cell certificate. To prove Gilbreath itself still needs actual-prime uniform charge/cap estimates, and a recovery proof at a single deep row must not be confused with an all-rows leading-wall theorem.
