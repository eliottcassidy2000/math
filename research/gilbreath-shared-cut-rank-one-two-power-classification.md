# Rank-one shared verdict cuts have at most two prime-local Pareto points

The [many-power shared-label frontier](https://github.com/eliottcassidy2000/math/blob/284bfb56c3dfd2ff0abdd5196066e11c2cd9fa9b/research/gilbreath-shared-label-arbitrary-prime-power-pareto-frontier.md) uses multiple independent row forms. With only one form, all positive-copy rank improvements at any fixed prime fit into an exact two-point classification, regardless of how many mandatory labels and cut rows are present.

Write the rank-one jump rows as r_i L(w), where L(w)=sum_j c_j w_j and c_j>0. Let b_i be the required signed verdict jump (zero for an unchanged verdict), and choose reference cut i=0 with b_0=1 and r_0>0. Put G=gcd_i(r_i−b_i r_0), allowing G=0. With m=v_p(gcd_j c_j), v=v_p(sum_j c_j), d=v_p(r_0), and v_p(0)=∞:

- If v_p(G)≤d, no p-power works.
- Otherwise with N mandatory labels and v=m, the only prime-local Pareto point is (p^(d+m+1),N).
- Otherwise with mandatory labels and v>m, the exact points are (p^(d+m+1),N+1) and (p^(d+v+1),N).
- With optional labels, there is only (p^(d+m+1),1) whenever the prime is feasible.

Any feasible composite still projects to a prime-power where the verdict difference remains nonzero. Thus the global frontier is obtained by removing dominated points from the union of these prime-local lists.

## Proof

Eliminate the common nonzero jump u using the reference row: the condition at p^a is exactly G L(w)≡0 and r_0 L(w)≠0 mod p^a. If v_p(G)≤d the first condition forces the second expression to vanish. Otherwise the first feasible modulus for a vector with finite v_p(L(w))=t is p^(d+t+1). Every L(w) has valuation at least m. If all labels are mandatory, rank N means the all-one vector and its valuation is v. When v>m, adding one copy of any c_j of valuation m gives t=m. This proves both optimalities and leaves no intermediate rank. With optional labels, choose one such c_j directly. A rank-one synthetic block can thus reproduce the [two-power Smith counterexample](https://github.com/eliottcassidy2000/math/blob/f7dda56f7f695bccf1f6e48f15145e393a19a01f/research/gilbreath-verdict-newton-shared-label-smith-modulus.md), but cannot furnish an arbitrary staircase on its own.

The distinction is rank of the *jump matrix*, not the number of marked rows, and does not require the exact jump sizes to occur on an actual prime array.
