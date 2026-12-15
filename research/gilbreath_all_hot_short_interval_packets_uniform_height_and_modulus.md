# All-hot consecutive-prime triangles in every sufficiently late short interval

Fix m≥2 and 0<ε<5/12. There is a constant c=c(m,ε)>0 such that, for every sufficiently large X and positive integers Q,H satisfying
```
Q+H ≤ c log log X / log log log X,
```
the interval [X,X+X^(7/12+ε)] contains m **consecutive actual primes** with the following properties:

- Their entire span is O_m(Q+H).
- Below the prime row, halve every cell of their difference triangle. Every such integer is divisible by Q and greater than H, and every two different cells differ by more than H.
- The primes themselves may all be required to be 1 modulo 2Q.

This combines the [all-hot translated packets](https://github.com/eliottcassidy2000/math/blob/3e32352f42dbc4658a0f860a37405933c5a0bba8/research/gilbreath_consecutive_prime_all_hot_injective_triangles_erdos_20261214.md) with the [short-interval and uniform-modulus construction](https://github.com/eliottcassidy2000/math/blob/3e32352f42dbc4658a0f860a37405933c5a0bba8/research/gilbreath_fixed_modulus_uniform_run_bound_via_short_prime_strings.md). In particular this is **uniform both in the starting interval and in two growing height/modulus parameters**, not just the existence of infinitely many translates of one fixed configuration.

## Prescribe a lacunary bank at the needed scale

Set θ=7/12+ε, θ'=7/12+ε/2. Fix k large enough in terms of m for [Maynard's short-interval Theorem 3.4](https://ora.ox.ac.uk/objects/uuid%3Aa08a24aa-e17c-4323-8aea-a1782d68c694/files/m19d2e3b9605819f668974f67909377e6#page=4). Let L be the least positive multiple of 2Q times k! that exceeds 2H. Thus L=O_m(Q+H), rather than O_m(QH). Write R=2^m+2 and use the offsets b_j=1+L R^j, 1≤j≤k. Modulo a prime p≤k all offsets agree; for a prime p>k the k offsets cannot exhaust the residue classes. The bank is admissible.

For every non-bank offset t between its endpoints, choose a distinct prime s_t exceeding b_k and coprime to 2Q. Writing S=Q+H, there are O_m(S) such t, so all these primes can be taken from [C_m S²,2C_m S²], enlarging the fixed constant also for small S. This is a direct consequence of the prime number theorem. Use the CRT, as in [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://arxiv.org/pdf/1311.7003#page=3), to choose
```
G = 2Q product_t s_t,
u ≡ 0 (mod 2Q),    u ≡ -t (mod s_t),    0 ≤ u < G.
```
The forms Gn+u+b_j remain admissible: at any p dividing 2Q their constant residues are 1; at s_t their constant residues are b_j−t, nonzero; elsewhere the coefficient is invertible and admissibility follows from the original shifts. Every non-bank entry Gn+u+t in the interval is composite for sufficiently large X.

The CRT modulus has log G=O_m(S log(2S)). The allowed S makes G at most a sufficiently small fixed power of log X, by choosing c small depending on m,ε. Apply Maynard's theorem to integer n for which [Gn+u+b_1,Gn+u+b_k] stays within [X,X+X^θ]. Its left endpoint is asymptotic to X/G, and its length is asymptotic to X^θ/G, which exceeds (X/G)^θ' for all large X. Both coefficient hypotheses hold uniformly: G fits the prescribed power of log(X/G), and u+b_j is O(G+S)≪X/G. Hence at least m bank sites are prime for one such n. All other positions are composite, so the first m prime sites within the bank interval are consecutive in the actual prime sequence. The theorem is not used to predict a particular subset of the bank.

## All the chosen subsets work

For the selected indices j_1<⋯<j_m, the r-th signed difference of the primes equals L times a polynomial in R. Its largest term has coefficient +1. All coefficients have magnitude at most 2^(m−1), and a difference between two such cells has coefficients of magnitude at most 2^m. With R=2^m+2, the sum of all smaller powers with these coefficient bounds is strictly smaller than one copy of the leading power. Consequently every signed difference is positive and the absolute-difference triangle is exactly the signed one; two cells with different starts or orders have distinct coefficient vectors and cannot coincide. All values and all nonzero pair differences after halving are multiples of L/2, which is a multiple of Q and exceeds H. The diameter b_k−b_1=O_m(S) proves the span bound.

## Consequence for local run rules

Choose m=d+w+1. In every interval of the stated size there is then a run of w consecutive depth-d half-gap values, all **positive, pairwise separated, above H, and divisible by Q**, in an O_m(Q+H)-span packet. Taking Q even also gives a normalized parity run, and putting any fixed collection of odd divisors into Q gives simultaneous divisibility. The construction is in a bounded-to-polyloglog local gap window, not under a claim of a global Cramér bound. It neither controls depths growing with X (m is fixed) nor touches the prime-2 anchored wall.
