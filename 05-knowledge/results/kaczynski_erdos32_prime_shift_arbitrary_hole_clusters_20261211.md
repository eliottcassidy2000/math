# Thin prime-shift banks bound arbitrary hole clusters, not just progressions

2026-12-11. [Gauss's linear local gap bound](gauss_erdos32_prime_shift_linear_local_gap_20261211.md) forces a hit on each long-enough progression. The same sieve moments, with a different entropy count, make one bank control **the number of missed points in every interval**. No assumption on how those points are arranged into progressions is needed.

Let F be nondecreasing, 1≤F(X)≤log X eventually, and set F₀=F(X^(2/3)), L=log X. There is a set of shifts A with A(X)=O(F(X) log X) such that:

1. In every interval of length at most L in [X,2X] there are O(L/F₀) uncovered integers.
2. If F₀≫log log X eventually (in particular F=(log X)^α, 0<α<1), the same conclusion holds in every interval of length at most exp(c F₀), with an absolute c>0.
3. These guarantees are robust: each subset of C L/F₀ targets in one such interval has Ω(L) distinct shifts hitting at least one of its points. Thus removing o(L) pertinent shifts preserves the cluster bound.

The second assertion controls a count in subexponentially long windows rather than only the largest consecutive gap. It still allows singleton holes, so it does not prove Erdős #32.

## One draw and an arbitrary target subset

Use Gauss's same shells and shift reservoir. For Y selected targets in an interval of length H, let Z be the number hit by one uniformly drawn shift. The first moment is comparable to Y/L. For each target, all forward differences from other targets are distinct and at most H. Since Σ_(h≤H) S(h)≪H for the pair singular series in the sieve bound, the second moment is

    E Z² ≪ (Y/L)(1+H/L).

Thus for H≤a fixed multiple of L, the probability of at least one hit is Ω(Y/L). Alternatively use the pointwise bound S(h)≪log log(3X) for 1≤h≤2X. This bound follows by splitting the prime factors of h at log(3X): use the Mertens product below the split, while the remaining factors contribute O(1) to the product because h has O(log X/log log X) such factors. It gives

    E Z² ≪ Y/L + Y² log log(3X)/L².

Thus with Y a sufficiently large fixed constant times L/F₀ and F₀≫log log X, the same hit lower bound holds uniformly even for long intervals. These estimates require only the upper sieve pair bound and the existing one-point short-interval prime theorem, not a many-prime asymptotic.

## Entropy pays for all subsets

In one shell with scale parameters L_j,F_j, take Y_j=ceil(L_j/F_j), and sample K_j=B L_j F_j shifts as in Gauss's construction, with B a sufficiently large constant. Work with Y_j-subsets; larger target subsets contain one. The expected hits of any such subset are ≫B L_j, and the probability of fewer than a fixed small multiple of that expectation is exp(−Ω(B L_j)).

For short intervals there are at most exp(O(L_j)) choices of interval endpoints and subsets. For H_j=exp(cF_j) the number is at most the endpoint count times binom(H_j,Y_j); its logarithm is O(L_j)+Y_j log H_j=O(L_j). Thus a union bound again produces a single bank meeting every test. Duplicate reservoir samples have vanishing probability, and can be excluded as before. Use the long tests on shells with F_j≥log log of the shell scale; whenever the final condition F₀≫log log X holds this applies on the relevant shells. A window in [X,2X] intersects at most two shells, so a set of at least C L/F₀ targets has a large-enough subset in one of them. Geometric growth of the shell logarithms keeps the same global shift bound. This proves all three assertions.
