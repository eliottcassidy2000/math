# Source faults shift the reserve threshold, except when they precede Rule 90

The [mixed fault lower bound](https://github.com/eliottcassidy2000/abstract-structures/blob/c24488cc2d7de59298ec1fdb3ec4c7b05ced5ecf/abstract-concepts/gilbreath-vertex-fault-and-pair-fault-reserve-margin.md) has a bank-by-bank equality. Let x be the known clean word, B_k the words of classwise minority reserve below k, and F any linear binary report bank. The least distance between transcripts from x and B_k, after at most s arbitrary **read-site** flips on each side but before report faults, is exactly the ordinary distance between F(x) and F(B_{k+2s}). This includes repeated or arbitrary parity reports.

Indeed a difference of the two transcripts is F(x+y+e+e'), with y∈B_k and wt(e),wt(e')≤s. The sums e+e' are exactly the Hamming ball of radius 2s. The Hamming distance of z to B_k is max(0,R(z)−k+1): reserve is one-Lipschitz, and repeated minority flips reach the threshold with that cost. Therefore B_k plus that ball equals B_{k+2s}, proving the identity. In particular, with R(x)=k+2s=K in one class, d=2t+e+1≥K−1, and sufficiently many majority sites, the [copied tight-carrier optimum](./gilbreath-copied-known-reserve-all-high-distances.md) transfers exactly: ceil(((K+1)d+K−1)/2), with its existing exception. For k=3, s=1, three wrong reports and no erasures, a clean reserve of exactly five requires **23 reports** in that model. The stronger assumption of a larger clean reserve can lower the budget.

## Raw drivers versus sites in a dyadic output block

If faults occur before the Rule-90/Pascal block L, replace the ordinary ball by its image L(Ball(2s)). It is not generally possible to shift the reserve threshold. For the anchored parity edge on a dyadic block P=2^m, label addresses 0,…,P−1. Modulo two the row at depth i is

`(La)_i = XOR_{j⊆i} a_j`

where subset is taken on binary digits. This is the Boolean zeta transform (one-sided Rule 90), self-inverse in characteristic two: an off-diagonal interval in the Boolean lattice has even size. The input basis vector at address zero maps to the all-ones output, and the basis vector at any one-bit address maps to its coordinate function. So a row with reserve P/2 can be made constant by **one** raw input flip. In contrast, at reserve target one, the source distance of an arbitrary output z from constant words is exactly wt((Lz)_{j≠0}); modding out the constant removes just the zero-address coefficient. With source faults alone and complete within-block XOR reads, a known row is separable from constant rows iff this named coefficient count exceeds 2s.

Thus the clean reserve and the raw-source robustness are two different quantities, even on an exact dyadic block. This is a deterministic parity result; it does not model the distribution of real prime gaps, and only applies where the named raw driver errors have the stipulated Hamming cost.
