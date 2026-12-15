# Twin sandwiches on a marked two-halving rail

Start from the archived [2/4/8 twin sandwiches](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md), [signed multiplication wedge](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_collatz_eighth_wedge_20261130/README.md) and [order-five 9/4 port count](https://github.com/eliottcassidy2000/math/blob/6085e1fc7cbe28b3d44ab3a3f46fc0f7dc0186cd/05-knowledge/results/growing_abc_prime_repair_20261203/MATRIX.md).

A marked table modulus is 8h+σ, not the marked entry n=6h+σ, where σ=±1. The signed update (3n+σ)/4 sends the latter to 6·(3h/4)+σ, exactly two halvings when 4 divides h. The plus flank uses ordinary accelerated Collatz; the minus flank uses the minus-one variant, not another ordinary Collatz orbit. The same addresses permit j forward and k backward steps precisely when D=4^j3^k divides h.

## Exact wheel theorem for an entire stretch

Now make the extra demand that all L=j+k+1 rungs have twin flank primes 6hᵢ±1. For a fixed wheel of odd primes ℓ≥5, require every flank to exceed its wheel primes; otherwise a flank can be the prime ℓ itself, which is a finite exception. For each ℓ define dℓ to be the order of 3/4 in Fℓ× modulo {±1}. The L successive time reads are L consecutive powers of 3/4, including negative exponents if starting inside the rail. The forbidden center parameters are precisely the signed copies of (1/6)(4/3)^t, for t in those L times. Therefore, independently of where the stretch starts, the number of surviving residue classes of h (and h/D) mod ℓ is exactly

    ℓ − 2 min(L,dℓ).

Indeed two forbidden pairs are equal exactly when their exponents are equal modulo dℓ, every such pair has two distinct residues, and zero always survives. With W the product of the chosen wheel primes, the count of admissible h modulo DW is the product of the displayed counts. This concerns the twin-flank constraint, independently of whether the square-offset sieve or actual orbit is also satisfied.

* At 5 the projective order is 2. Two successive twin sandwiches force 5|h. The sole tiny forward pair with a flank equal to 5 would start h=4 and h'=3, but 6·4+1=25, so it is not an exception.
* At 7 the multiplier is −1, projective order 1. Only h=±1 mod 7 is excluded, regardless of length, provided the flanks exceed 7.
* At 11 the projective order is 5, so five rungs above the wheel force 11|h as well as 5|h.
* At 13 the projective order is 3, leaving seven residues at every length ≥3. Longer does not necessarily mean more excluded residues.

An actual two-rung stretch is h=40,30 with flank pairs (239,241) and (179,181). An actual three-rung example is h=213360,160020,120015, giving the pairs (1280159,1280161), (960119,960121), (720089,720091); trial division suffices. The orbit-to-wheel count is unconditional; the existence of infinitely many all-prime stretches of any length is not proved. For a fixed finite length the linear forms in the initial h/D are admissible in the prime-tuples sense: their constant terms are ±1, so argument zero passes every single modulus. The same point cannot be used to conclude all-prime realization.

## What 9/4 measures, and what it does not

At order five the port ratio 9/4 is (6/4)², arising from two independent contact choices. In the marked rail the two consecutive transitions have slope (3/4)²=9/16, because each transition uses two halvings. The denominators change actual retained symmetry: mod 7, 9/16 is 1, but 9/4 is 4 and has order 3. Thus replacing a carried two-step sign-marked address by the independent contact ratio provably changes the wheel. Compare the [Bott gluing and Rule 90](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/four-tournament-gluing-rule90-and-cyclic-sign-descent.md) model: the reason to carry addresses or signs is to test a common witness, not simply count individually admissible local entries.
