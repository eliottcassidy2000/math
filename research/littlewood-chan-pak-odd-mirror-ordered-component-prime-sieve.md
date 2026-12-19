# Ordered components give an exact prime sieve for the odd Chan–Pak lift

In [Weil's one-reversed-mirror-pair construction](https://github.com/eliottcassidy2000/math/blob/75a1138d35213dd31a4f918455e5429e89238dcd/research/weil-chan-pak-one-reversed-mirror-pair.md), the full path count is H(Q)²+2K(Q,u)². Here H counts Hamiltonian paths of the marked shore Q, and K counts ordered covers by two nonempty paths such that the second starts at u. Write S(Q,u) for the number of full paths starting at u.

For a tournament B define the ordered two-cover count allowing empty paths:

    D(B)=Σ_(X⊆B) H(B[X]) H(B[B\X]),    H(empty)=1.

If Q⊕B means every arc from Q to B, appending B with the mark still in Q gives the diagonal update

    H(Q⊕B)=H(Q)H(B),
    S(Q⊕B,u)=S(Q,u)H(B),
    K(Q⊕B,u)+S(Q⊕B,u)=D(B)·(K(Q,u)+S(Q,u)).

If a nonempty A is prepended, instead

    H(A⊕Q)=H(A)H(Q),     S(A⊕Q,u)=0,
    K(A⊕Q,u)=H(A)·(K(Q,u)+S(Q,u)).

In particular **the full lift count is divisible by H(A)²** for every nonempty ordered prefix A preceding the marked component. A prime output forces H(A)=1, hence A transitive. This adds a simple structural restriction to the prime lane. It does not produce every prime or prove Chan–Pak.

## Proof of the transfers

The quantity K+S counts ordered path covers with the first path allowed to be empty and the second nonempty and starting at u. When appending B, each path meets its Q and B portions in that order; its B portion may be empty. The choices in Q form just such a marked cover, and the choices in B form a D(B)-cover. Every combination concatenates because all cross-arcs point forward. For prepending A, the marked second path cannot contain A vertices, leaving all of A in the first path. Its A portion is a Hamiltonian path; its Q portion may be empty. This gives the second identity and also why the full path-start count then vanishes.

If H(A)=1, A cannot contain a directed triangle. To see this without a counting theorem, a triangle has three Hamiltonian paths and each can be extended to a Hamiltonian path on A by inserting the remaining vertices one at a time, preserving the order on the triangle. Inserting a vertex into a directed path always succeeds at the first switch of direction, or at an endpoint. The three preserved triangle orders are distinct. Thus H(A)=1 iff A is transitive.

## The resulting arithmetic parameters

Write Q=A⊕C⊕B₁⊕…⊕B_j with the mark in C. Put H₀=H(C), S₀=S(C,u), U₀=K(C,u)+S(C,u), P=∏ H(B_i), V=∏ D(B_i). With no prepended A the pair driving the count is

    (H,K)=(H₀P, U₀V−S₀P).

With a nonempty prefix, even a single new source, it is instead

    (H,K)=H(A)·(H₀P, U₀V).

Thus a single source can switch which quadratic value is being tested without changing the marked component or suffix. For nonempty B, D(B) is even by complement-pairing subsets (and divisible by four when |B|≥2, since all products are odd by Rédei's theorem). If C is a singleton and the suffix is a chain of j singleton blocks, the first formula gives H=1, K=2^j−1; the second gives K=2^j when the prefix is transitive. The latter yields 1+2^(2j+1), divisible by 3, so that entire source-padded subfamily produces no primes above 3. This is a separate obstruction from the even self-converse mod-four rule.
