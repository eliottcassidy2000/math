# Compressing the composite guards in the two-spike prime lift

The [quadratic-span two-spike endpoints](https://github.com/eliottcassidy2000/math/blob/e6418939e2e789957f02b8b3828c1fc039a32d92/research/gilbreath-two-spike-quadratic-span-uniform-prime-wheel.md) are admissible for every depth K, with span S=3K²+33K+90. A [named omitted point](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-two-spike-exact-missing-endpoint-guard.md) can still require a prime exceeding 2K+10. But that does not force a distinct large prime for each omitted offset. **For any admissible endpoint set E⊂[0,S], one can force every omitted point composite with only O(S/log S) extra large primes, and the entire guard modulus has log size O(S).** The constants are uniform in E. For the two-spike words this gives O(K²/log K) large guards at log-modulus cost O(K²), rather than the direct one-per-hole cost O(K² log K) in log modulus. This construction still needs Dickson for the desired endpoints to be prime.

## Choose an arbitrary admissible small-prime bank

Take z=floor(S^(1/5)). For each prime p≤z choose any residue a_p not occupied by E mod p and impose start ≡ −a_p mod p. This marks many omitted offsets as composite without ruling out an endpoint. No alignment between residues for distinct primes is needed.

Let R be the offsets in [0,S] that hit none of these chosen classes. We prove |R|=O(S/log S) uniformly, including all of E in this bound. For any square-free d≤z put I_d(b)=1 if b is in all the chosen classes for primes dividing d; I_1=1. By CRT the intersection for d,e occupies exactly one class mod lcm(d,e), so its count in [0,S] differs from (S+1)/lcm(d,e) by at most one. For weights λ with λ_1=1, the sum inside the square equals one on R, giving

    |R| ≤ sum_b (sum_d λ_d I_d(b))²
        ≤ (S+1) sum_(d,e) λ_d λ_e / lcm(d,e) + (sum_d |λ_d|)².

To see explicitly which weights suffice, use gcd(d,e)=sum_(r|d,e) φ(r) to rewrite the quadratic form as sum_r φ(r)y_r², where y_r=sum_(r|d) λ_d/d. Take

    G = sum_(r≤z) μ(r)²/φ(r),
    y_r = μ(r)/(φ(r)G) for square-free r≤z,
    λ_d = d sum_(d|r) μ(r/d)y_r.

Finite Möbius inversion gives λ_1=1 and quadratic cost 1/G. For square-free d, writing r=ds gives |λ_d|≤d/φ(d)≤d, because the residual sum of μ(s)²/φ(s) is at most G. Thus the interval error is O(z⁴). Also G≫log z: φ(r)≤r and square-free integers have a uniform positive lower density by the union bound for divisibility by d², d≥2, so their harmonic sum has logarithmic growth. We obtain |R|=O(S/log S)+O(S^(4/5)) as claimed. These are elementary upper-bound sieve weights; no prime-distribution estimate about the endpoint forms is used.

## Finish the guards

For each still-unmarked b in R but outside E, assign a distinct prime q_b>S and impose start ≡ −b mod q_b. The prime number theorem supplies the required O(S/log S) primes in [S,AS] for some absolute constant A. Their size ensures b does not collide with any endpoint modulo q_b. The small-prime modulus contributes at most O(z log z) to log Q by the crude product bound. The large primes contribute O((S/log S) log(AS))=O(S).

The congruences combine into one progression start=a+Qt. At each prime dividing Q no desired endpoint has a fixed divisor, by construction. At other primes the progression is invertible and admissibility of E still applies. Thus Dickson gives arbitrarily large choices of t with every desired endpoint prime; all holes are composite thanks to fixed proper factors. The proof reduces the guard count and the encoding size, not the number of desired primes. It does not bound the least successful starting prime or the prime-2 wall.
