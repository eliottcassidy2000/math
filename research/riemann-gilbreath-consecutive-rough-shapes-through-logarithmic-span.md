# All carry chambers contain consecutive rough shapes through a near-logarithmic span

**Status:** Unconditional statement about consecutive rough integers and bounded almost-primes. It does not show these integers are primes or control the Gilbreath wall anchored at 2.

## Ingredients and result

Use the [growing six-flank chamber sieve](https://github.com/eliottcassidy2000/math/blob/41687579f318080982e4c11b93888a40460c3c00/research/zeckendorf-dyadic-sandwich-growing-wheel-chamber-sieve.md) for the rotation counting estimate, and the [older signed-chamber Dickson lift](https://github.com/eliottcassidy2000/math/blob/main/research/weil_gilbreath_fold_chamber_saturated_residue_dickson_lift.md) for the idea of having the skipped positions carry separate witnesses. The [frozen-prefix example](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_moment_alias_after_arbitrary_true_prime_prefix_20261215.md) is a different limitation: it preserves the actual anchored prefix but not genuine prime continuation. Here we prescribe a mobile shape and impose actual adjacency in the rough set.

Fix the number k of marked positions and 0<δ<1/2. Let ℓ be the product of odd primes ≤k+5. In the interval after the *shared* sandwich flank 2u+1 prescribe

    0 = h_0 < h_1 < ... < h_(k−1) ≤ H,   all h_i divisible by 2ℓ.

There are c_δ>0 (allowed to depend on k as well) and β=β(k,δ)>0 with the following conclusion, for all sufficiently large X. Uniformly for each such template with H≤c_δ log X/log log X, and each depth-K carry chamber J for K≤(1/2−δ)log₂X, some X/2<u≤X in J has:

1. All six forms 2u±1,4u±1,8u±1 and all the selected labels 2u+1+h_i free of prime factors ≤X^β.
2. Every *unselected* integer strictly between 2u+1 and the last label has an actual prime divisor ≤X^β. In particular the chosen labels are consecutive in the X^β-rough set, and no genuine prime lies between them.

Each selected label has a bounded number of prime factors, counted with multiplicity. Any fixed difference shape fits the statement for large X after the fixed odd dilation ℓ on its half-gaps; exact comparisons, including ties, are preserved by dilation. Multiplying by ℓ need not preserve magnitude.

## Shared guard and uniform accounting

Take H=max(2,h_(k−1)). For every unselected even offset t, 0<t<h_(k−1), choose a different odd prime q_t>4H+5, all ≤C_k H log(H+2). There are enough by the prime number theorem (adjust the absolute multiplier for the finite small H). Put u in the CRT progression

    2u+1+t = 0 mod q_t   for every skipped even t,
    Q = ∏_t q_t.

Odd offsets give even integers, already disposed of by 2. Modulo q_t, the selected offset forms have nonzero residues h_i−t, and the six sandwich forms give −t, −t−2, −2(t+1)±1, −4(t+1)±1. None is zero as an integer and every magnitude is below q_t. This is why one can share the original flank and the original rotation seed without reference to independent shape and sandwich variables. For large X all q_t are below X^β, and the target integers are larger than q_t. Finally log Q≤O_k(H log(H+2)), so choosing c_δ small ensures Q≤X^(δ/4).

There are k+5 distinct linear forms after counting the shared flank once. At each odd p≤k+5, the original u=0 class avoids every form by the chosen dilation. Modulo 2 all forms are always odd. Other primes outside Q cannot have all their classes covered by those k+5 roots. The primes in Q already divide none of the selected forms on the guarded progression. The sieve dimension is bounded by κ=k+5 uniformly in the offsets: ρ(p)≤κ, and the finite small prime factors of the sieve product are bounded below uniformly by admissibility. In using the fundamental lemma, the dimension condition on product intervals follows from this bound and the usual Mertens estimate, with a constant depending only on κ. In particular V(z)≫_k(log z)^(−κ).

For squarefree d coprime to Q, the forbidden simultaneous divisibilities occupy ρ(d) classes modulo Qd, inside the chosen class modulo Q. Apply the chamber progression estimate from the six-flank note to these classes. The main term before sifting is (X/(2Q))|J|. The remainder at d is O(ρ(d)Qd log(2X)). Up to D=X^(δ/4) the total remainder is

    O_k(Q D² (log X)^(κ+1)),

using ρ(d)≤κ^ω(d)≤τ_κ(d). Meanwhile |J|≫X^(−1+2δ), so the main term is ≫X^(2δ)/Q. With Q≤X^(δ/4), the exponent of the error is at most 3δ/4 and that of the main term at least 7δ/4; logarithmic losses are harmless. The dimension-κ lower-bound fundamental lemma at z=X^β, with δ/(4β) sufficiently large, now gives ≫_{k,δ}X|J|V(z)/Q guarded survivors. This proves both claims. In particular all the unsieved sites have witnesses that persist as the cutoff grows, not merely permission to be composite.

## What the adjacency test does and does not decide

It is not only a marked-endpoint almost-prime example: the rough endpoints are genuinely consecutive in a growing sieve set, and genuine primes are absent between them. Thus even that relational constraint is compatible with every fixed comparison shape and all the fine phase chambers. The missing step is making *the named survivors themselves* prime at the same seed, while keeping magnitudes useful to the absolute difference and, for the conjecture, relating the moving window to the fixed wall starting at 2.

A concrete strengthening target is reducing the size of Q for templates with larger span while keeping all marker forms unblocked. The current near-logarithmic range comes from assigning one prime per skipped odd integer, not from a proven upper limit on shared witnesses.
