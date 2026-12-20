# The all-middle Pascal row is an exact two-state bridge

The [odd-base stability theorem](https://github.com/eliottcassidy2000/math/blob/851fda965644644063d2a29f4f807636bb1df25d/research/gauss-gilbreath-odd-base-extremal-row-carry-variance.md) identifies the leading variance on the all-middle row. Its full finite first two moments have a closed form. Let q be an odd prime, M=(q^k−1)/2, J uniform on {0,…,M}, and C=v_q binom(M,J). Define

    ρ=1/q,     A=(1+ρ)(1−ρ^k)/[(1−ρ)(1+ρ^k)].

Then

    E C=(k−A)/2,      Var(C)=(k A−A²)/4.

In particular, with g=(q+1)/(q−1), the exact constant correction is −g²/4:
Var(C)=gk/4−g²/4+O_q(k q^(−k)). For q=3 this is k/2−1+O(k·3^(−k)). These are moments of the actual uniform row, not independent digits in place of that conditioning.

Proof. Before conditioning J≤M, the borrow flips with probability (1−ρ)/2 at either state, since the row digit is always (q−1)/2. Thus its spin S_i=(−1)^(borrow after i digits) can be written as a product of i independent signs of mean ρ, with S_0=1. The row restriction is exactly S_k=1. The elementary identity 1[S_k=1]=(1+S_k)/2 gives

    E(S_i | S_k=1)=(ρ^i+ρ^(k−i))/(1+ρ^k),
    E(S_i S_j | S_k=1)=(ρ^d+ρ^(k−d))/(1+ρ^k),  d=|i−j|.

Let U=Σ_(i=0)^(k−1) S_i; the endpoint condition makes C=(k−U)/2. The first identity sums to A. In summing the second, pair d with k−d: the two terms have weights k−d and d, which sum to k. Including the diagonal gives E U²=k[1+2Σ_(d=1)^(k−1)ρ^d/(1+ρ^k)]=kA. This exact finite cancellation is the bridge contribution that a free-digit approximation would hide.

There is an immediate marked interpretation of the entire law: choose Bernoulli flips of probability (1−ρ)/2 at the k digit boundaries and condition their count to be even. Then C is the sum of the lengths of alternating intervals between paired flip sites. In the first nontrivial case k=2 there are only no flips or two flips, so the count is supported on {0,1}. No prime-gap conclusion follows from the row model.
