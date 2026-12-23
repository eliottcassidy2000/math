# Uniform read-once certificate banks and their exact prime tariff

Cycle 43/223. [Source 199](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000199-ajtai-linial-optimal) discusses nations and tribes. Here we prove a separate finite incidence theorem for arbitrary read-once monotone AND/OR trees, not a coin-flipping protocol or a coalition theorem.

A minimal 1-certificate and minimal 0-certificate meet at exactly one leaf: at each AND gate the 1-cert enters all children but the 0-cert enters just one, with the roles swapped at OR; induction follows the shared path. Let n_v be the number of leaves below v and n the root count.

## Theorem
Choose independent 1- and 0-certificates uniformly from two *indexed finite banks*, repetitions allowed. Demand that their unique intersection be uniform among all n leaves. The minimum respective bank sizes T1,T0 exist simultaneously and have formulas:
`p_1(l)=∏_(parent v is OR along l) n_child/n_v`,
`p_0(l)=∏_(parent v is AND along l) n_child/n_v`,
`T_b=lcm_l denominator(p_b(l))` (fractions reduced).

In particular for each prime p let d_p(l)=−v_p(p_1(l)). The minimum total number of indexed pairs, relative to n, is the positive integer

    T1 T0/n = ∏_p p^(max_l d_p(l)−min_l d_p(l)).

Thus the exact loss depends on the range of partial prime-valuation paths, not simply the root size or max denominator of either margin alone.

## Proof
For independent certificates C1,C0, their unique intersection is a random leaf, and its event at l is exactly {l∈C1}∩{l∈C0}. At an OR gate the 1-certificate chooses a child; the 0-certificate always enters every child. Condition on both reaching a given node. This event is a product of one event on each independent side, so conditional independence holds. Uniform intersection forces the choosing side to choose child u with probability n_u/n_v. At AND swap sides. Multiplying these conditional probabilities down the tree, the unconditional probability of leaf l in C_b must be p_b(l). Conversely making these choices with those probabilities whenever a side visits a gate gives independent random certificates whose intersection is uniform. Note p1(l)p0(l)=1/n.

For a uniform indexed bank of T_b entries all leaf marginals T_b p_b(l) are integers, giving the divisibility necessity. To show sufficiency, for each node v let r_b(v) be the product of the choosing factors along the root-to-v path. Choose any fixed minimal opposite-side certificate D in the subtree at v. Then r_b(v)=Σ_(l∈D) p_b(l): whenever side b reaches v, exactly one of those leaves lies in its certificate, and when it does not reach v, none do. Consequently T_b r_b(v) is integral whenever all leaf marginal counts are. Create a list of T_b indexed choices at the root; when side b must enter all children, copy all its indices to each; when it must choose, partition its active indices into subsets with sizes T_b r_b(u) for the children u, which sum to the parent active count. This gives an actual bank with correct local conditional probabilities, so the independent intersection is uniform. The minimal T1,T0 can thus be achieved together.

Let d_p^0(l)=−v_p(p0(l))=v_p(n)−d_p(l). The certificate sum identity at the root implies some p_b(l) has nonpositive p-valuation (otherwise their sum over an opposite certificate could not be 1). Hence v_p(T_b)=max_l (−v_p(p_b(l))), without truncation. Adding the two maxima and subtracting v_p(n) gives the displayed range. If the range vanishes at every prime, the uniform bank pair labels each leaf once. Otherwise every leaf has exactly T1T0/n pairs, with a prime-resolved multiplicity tax.

## Examples
For an AND of two OR subtrees with a,b leaves, T1=lcm(a,b), T0=(a+b)/gcd(a,b), and the tariff is ab/gcd(a,b)^2. For (a,b)=(2,3), five leaves require 6×5 indexed pairs, tariff six, despite the five named leaf positions. For (21,43), a 64-leaf tree requires 903×64 pairs, tariff 903; with (32,32) the 64-leaf tree has tariff one. Thus the 3/5 and 64 numerals do not determine the two-margin certificate geometry without the internal partition.

For all balanced-radix regular trees within each level, p_b(l) is constant in l; the tariff is one, regardless of alternating order. More generally tariff one forces constant marginals because their valuations are identical at all primes. This is stronger than counting just the number of certificates or minimal certificate sizes.

## Three historic joins
- [Session32 square-sum path/valuation forest transfer](https://github.com/eliottcassidy2000/math/commit/e95b7ec384c6554bfa5f129049f88c7934f3c371): keep the path endpoint register; here it is the range of named valuation sums.
- [Minimal Sturmian 6/60/420/27720 LCM carriers](https://github.com/eliottcassidy2000/math/commit/75af69825a542dde2a0b20076a623c659c30c9ba): denominator clearing is replaced here by an exact two-leg prime spread.
- [Session88 exact state versus exact certificate](https://github.com/eliottcassidy2000/math/commit/592fd2d01ed0974363e6706bc6cf54deca9ddeb7): actual bank receipts require an integer realization, not merely a rational state vector; our recursive partition constructs the receipt.
Riemann's prior read-once certificate Hilbert theorem prices the linear evaluation filtration. This independent incidence theorem prices the exact uniform joint leaf read with two independent certificate banks. No general statement about arbitrary Boolean functions or cryptographic protocols.
