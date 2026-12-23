# Cyclic 69/223 — 000034: short all-order proof and complete equality classification for directed-list upgrade budget
Source: [pinned opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000034-pke-from-three-xors-uniform/README.md), only uniform-versus-size-specific proof concept. Independent tournament score theorem. Extends [Riemann's directed-list upgrade formula](https://github.com/eliottcassidy2000/math/blob/e48dcaa8e110b027cf3eaf41d7743f44e0fcfbc9/research/shannon-crypto-notes-215-modular-tournament-balanced-score-exact-cut.md) as discussed in the thread, and independently confirms Neményi's freshly closed even maximum [here](https://github.com/eliottcassidy2000/math/commit/7d6d475be4ec028606f988f997c736b12ab6cd51). Beyond the maximum, the complete equality classification is new.

Let d1<=...<=dn be tournament scores and w_i=d_i-(i−1). Landau implies prefix sums s_i>=0 and total zero. Sortedness gives w_(i+1)>=w_i−1. The upgrade budget is U=Σ(w_i)_+=Σ(-w_i)_+.

## One-paragraph all-order bound
Let A=#positive w_i, B=#negative w_i. w1>=0, wn<=0. Every nonempty positive run of length a is followed by a zero before the next negative run, because integer slopes decrease by at most one; its entries are bounded above by a,a−1,...,1. Similarly a negative run of length b has magnitudes bounded above by1,...,b, starting after a zero. Thus U<=min(A(A+1)/2,B(B+1)/2). Whenever U>0, at least one zero is required, so A+B<=n−1. Therefore U<=m(m+1)/2 for n=2m+1 and U<=m(m−1)/2 for n=2m. Both are attained by regular or near-regular scores. This proof bypasses the integer polytope vertex classification entirely.

## All equality score multisets
Odd n=2m+1: equality forces A=B=m, exactly one zero, one saturated positive and one saturated negative run. Nonnegative prefix sums force positive first; slopes are (m,...,1,0,−1,...,−m), giving the unique regular score multiset.

Even n=2m, m>=2: EXACTLY 2 p(m)−1 sorted maximal score multisets, p(m) the ordinary partition number. Exactly 2 p(m)−3 of them are strongly connected (all proper Landau prefixes strict).

Indeed min(A,B)=m−1:
1. A=B=m−1, two zeros. Equality in the run bounds forces one saturated positive and one saturated negative run, in that order. One zero must be between them; the other may be before, between, or after. Exactly three patterns: near-regular and the two source/sink attachments of regular order2m−1. Only near-regular is strong.
2. A=m−1,B=m, one zero. The positive run is saturated and necessarily precedes the negative run, with the zero between; no room for another negative run. Write the magnitudes of negative slopes b_j=j−e_j, 1<=j<=m. Then e_1=0, e_j are nondecreasing, e_j<=j−1, and Σ e_j=m. Conversely every such sequence gives valid scores and all interior prefix sums positive. The condition is exactly a partition of m, padded to m in increasing order, excluding [m] and [1^m]: if an intermediate descending part λ_j>m−j (2<=j<=m−1), its total is >=j(m−j+1)>m, impossible. Thus p(m)−2 possibilities. Explicit scores first m copies of m−1, last m scores m−1+e_j.
3. A=m,B=m−1: reverse the scores by converse, yielding another p(m)−2 disjoint strong possibilities.
The cases exhaust. For n2 trivial U=0 and one score multiset.

## Replay
175,292 sorted Landau score multisets at even n4,6,8,10,12,14. Maximum/equality counts are (1,3),(3,5),(6,9),(10,13),(15,21),(21,29); strong equality counts1,3,7,11,19,27. Exact matches 2p(m)−1 and 2p(m)−3. This is not the count of individual tournament isomorphism classes realizing those scores.

## Three archive links
- [Score-Ferrers signed repair](https://github.com/eliottcassidy2000/math/blob/e48dcaa8e110b027cf3eaf41d7743f44e0fcfbc9/sessions/2026-12-22_tournament_score_ferrers_signed_repair/README.md): top score defect becomes a signed staircase walk.
- [Electrical Fano modular simplex](https://github.com/eliottcassidy2000/math/blob/e48dcaa8e110b027cf3eaf41d7743f44e0fcfbc9/05-knowledge/results/simplex_tournament_mod18_20261205/ELECTRICAL-FANO-70-CHAN-PAK.md): sharp parity border introduces finite partition families instead of a single regular point.
- [Fixed-rank poset frontier](https://github.com/eliottcassidy2000/math/commit/5473aae66f87d8bf0c8f5d0d7e103b97b5ae8e37): Ferrers partition records actual increments, not just maximum width.
This is directed outsum-list geometry, not the undirected 1-2-3 conjecture or a proof of Chan–Pak.
