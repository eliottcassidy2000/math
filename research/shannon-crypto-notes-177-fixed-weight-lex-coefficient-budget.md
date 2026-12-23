# Exact fixed-weight lexicographic coefficient budget

Circular pass 6/223. [Source 177](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000177-cutting-planes-need-large-coefficients) claims cutting-planes length separation by coefficient magnitude, using a triangle-DAG comparison carried through a game. Intro/game/idea read; formal build not run. This theorem isolates one finite scalar-score comparison model.

Let k bits have fixed Hamming weight r, 1<=r<k. Require integer score Σ w_i x_i to increase strictly in ordinary binary order. The least coefficient spread is W_(k−1), and least max absolute coefficient is ceil(W_(k−1)/2), where W_0=0 and for i>=1

t_i=min(r,k−r,floor((i+1)/2)),
W_i=1+Σ_{i−t_i<=j<i}W_j−Σ_{0<=j<t_i−1}W_j.

Proof: single bit exchanges force w_0<...<w_(k−1). At highest differing bit i the exclusive shores each have t bits; one has i plus t−1 lower bits, other has t lower bits. Exactly t<=t_i is possible because enough disjoint lower bits and r−t common bits exist. For any t the worst comparison places the largest t lower weights on the losing shore and the smallest t−1 lower weights on the winning shore. This worst difference grows monotonically with t, since the next largest weight exceeds the next smallest. Therefore feasibility is precisely the displayed recurrence with >=. Subtract w_(i−1) to get the gap condition w_i−w_(i−1)>=1+Σ_{a=0}^{t_i−2}(w_(i−t_i+a)−w_a). Every difference is a nonnegative sum of earlier gaps; induction minimizes all gaps simultaneously by equality. Shifting coefficients by a common integer preserves fixed-weight comparisons, and centering attains ceil(spread/2).

For r=1 or k−1, W_i=i. For r=2 or k−2, W_i=F_(i+2)−1, Fibonacci F_1=F_2=1. Thus the two-mark slice already grows exponentially, with exact golden coefficient budget: 0,1,2,4,7,12,20,33,54,88,143,232. Fixed effective r>=2 eventually gives an r-bonacci recurrence with a constant offset. At k=12, spreads for weights 1,…,6 are 11,232,504,626,661,667, symmetric under r↔k−r. All bitstrings in every fixed-weight layer through k=12 were checked. The unrestricted binary order instead requires superincreasing weights and maximum absolute coefficient >=2^(k−1), as there is no free shift when weights differ.

Archive roots:
- [chorded-cap-balanced-fibers-cospectral-hamilton-gap.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chorded-cap-balanced-fibers-cospectral-hamilton-gap.md)
- [decreasing-minimum-fiber-distinguished-cayley-edge.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/decreasing-minimum-fiber-distinguished-cayley-edge.md)
- [complete-cross-bank-rectangle-splitting.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/complete-cross-bank-rectangle-splitting.md)
Balanced chord fibers illustrate that matching aggregate weights does not preserve Hamilton information; here matching Hamming weight does not preserve binary comparison. The decreasing Cayley word has one named final bridge, analogous to the unique leading differing bit. Cross-bank rectangle splitting motivates exactly pricing the two exclusive shores. This is a scalar-score restriction, not a result for arbitrary adaptive proof systems, Chan–Pak, or the polynomial hierarchy.
