# A genuine omitted prime in every sufficiently wide Ferrers chamber

**Result.** Neither the integer difference shape nor its complete comparison signs, even with a narrow golden phase chamber, force whether the unmarked interior contains zero or exactly one actual prime in an almost-prime skeleton. The skeleton uses one fixed odd dilation for both outcomes. A finite example further shows both outcomes with all marked endpoints prime. This does not prove the all-prime construction uniformly in the chambers, or Gilbreath's conjecture.

Start with the [growing-wheel chamber sieve](https://github.com/eliottcassidy2000/math/blob/main/research/zeckendorf-dyadic-sandwich-growing-wheel-chamber-sieve.md), the [prime-insertion complexes](https://github.com/eliottcassidy2000/math/blob/8da5db00461cb8e659e90172ec4717a3acf9ffdb/research/gilbreath-prime-insertion-complex-universality-and-next-prime-gap.md), and the [Rule 90 marked tournament comparison](https://github.com/eliottcassidy2000/math/blob/c9d00bcd497c6fcac65c3bd56018a4fc30a75ec2/research/erdos-zeckendorf-rule90-metagraph-chambers-growing-wheel.md). The extra input is a prime-weighted Fourier bound. Unlike merely allowing an inserted site on a wheel, the inserted site here is an actual prime.

## Fixed template and two actual interior masks

Let 0=h_0<…<h_(s−1) be an integer skeleton with s≥2. The differences between its successive entries may be any fixed positive integer list. Let D_0 be the product of the odd primes at most s+1, D=3D_0, and u_i=2D h_i. Choose a desired gap i. Its designated interior slot is b_1=u_i+2D_0; also set b_0=u_(s−1)+2D_0, outside the block. For each mode j=0,1 we will place a real prime at x+b_j. For θ_x={α(x+1)}, α=(√5−1)/2, there exist constants β,δ>0 such that, uniformly over intervals J of length at least X^(−δ), for all sufficiently large X:
- there are ≫ |J|X/(log X)^(s+1) odd translations x with θ_x in J and all marked x+u_i free of prime factors ≤X^β;
- in mode 0 none of the unmarked sites of [x,x+u_(s−1)] is prime;
- in mode 1 precisely the chosen unmarked site x+b_1 in that block is prime.

Constants may depend on the fixed shape and chosen gap. Each marked endpoint is a bounded almost-prime, counting multiplicity. On normalizing the even gaps by two the shape is multiplied by the same fixed **odd** D in both modes. Positive dilation preserves every comparison and tie and all parity bits when applied to that normalized list. In either mode the marked shape itself is not being inferred from a density model.

## Proof

Fix a mode and write p=x+b_j, v_i=u_i−b_j. For each unmarked even offset g inside the block other than the desired true-prime slot, choose a distinct odd prime ℓ_g larger than every nonzero absolute difference of any positions in use and larger than s+1. Impose p≡b_j−g mod ℓ_g. The enforced class is invertible, and no marked p+v_i vanishes there. Choose p odd. These CRT constraints give an invertible class a mod a fixed Q; at large X every guarded x+g is composite. Odd offsets from the odd x are automatically even composite. In mode 0 the anchor is exterior, so every omitted slot is guarded.

Now sieve the marked endpoints p+v_i while p varies over actual primes in (X,2X], p≡a mod Q, with the shifted phase in J. For a prime ℓ not dividing Q, let ν(ℓ) be the number of distinct invertible roots of ∏_i(p+v_i) mod ℓ. It vanishes for ℓ≤s+1 since every v_i is a multiple of those primes (including 2), while above s+1 we have ν(ℓ)≤s<ℓ−1. Except at finitely many primes, ν(ℓ)=s. For squarefree d coprime to Q this gives ∏_{ℓ|d}ν(ℓ) classes modulo Qd, all invertible. The local density on the prime anchor is g(ℓ)=ν(ℓ)/(ℓ−1), and its sieve product has size comparable to (log z)^(−s).

For clarity, here is the remainder estimate behind the lower-bound sieve. Apply [Banks–Shparlinski, Theorem 4.2](https://arxiv.org/pdf/0708.1015#page=7) with γ=α. A sufficiently small constant α-independent exponent is not needed: just take σ>0 small for this fixed γ. For moduli q≤X^σ and Fourier frequencies k≤X^σ the weighted nonconstant character sums are O(X^(1−η_0)) for some η_0>0, uniformly in the reduced class, by subtracting the bounds at 2X and X. Removal of prime powers loses O(X^1/2 log² X); reducing σ if necessary and using the standard Erdős–Turán interval inequality for the nonnegative prime log-weights gives
```
weighted primes with phase in J, in class c mod q
 = |J|·(θ(2X;q,c)−θ(X;q,c)) + O(X^(1−η))
```
with some η>0, uniformly in the interval and class. Here θ(Y;q,c) sums log p for primes p≤Y in that class. The shift from p to x affects the Fourier phase, not the bound.

Take sieve level X^ρ with ρ sufficiently small compared with σ and η. The sum of the Fourier errors over d≤X^ρ and their root classes is O(X^(1−η/2)) after choosing ρ small; the class multiplicity is at most s^ω(d). For the zero frequency, Bombieri–Vinogradov supplies arbitrary logarithmic saving after weighting by s^ω(d): by Cauchy–Schwarz, the unweighted error sum has arbitrary log saving, and the sum with the squared multipliers is bounded trivially by X times a fixed power of log X. Indeed a progression error at q=Qd is ≪ X(log X)^2/d, and the Euler product bounds ∑_{d≤X^ρ} s^(2ω(d))/d by a power of log X. Crucially this zero-frequency error is multiplied by |J|. Thus the total remainder is O_A(|J|X/(log X)^A + X^(1−η/2)). Taking δ<η/2 absorbs the power error even for the narrowest allowed chambers.

Use the lower-bound fundamental lemma (dimension s; see [Iwaniec, Rosser's sieve](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf=)) with z=X^β and ρ/β a sufficiently large fixed constant. The main term is ≫ |J|X/(log X)^s in log-prime weight, and the remainder is smaller, proving the claimed count after division by log(2X). Since the marked numbers are O(X) and each prime factor exceeds z, each has at most 2/β prime factors for large X. No assumption of independent successive primes has been made.

## Replay with all endpoints prime

With h=(0,1,3) and D=9, the marked offsets are (0,18,54) and the chosen hole is +6. Exact trial division and integer-square-root phase computation verify:
```
start    marked prime endpoints         all omitted primes in the block
665659   665659, 665677, 665713          none  (and 665719 is prime)
500723   500723, 500741, 500777          500729 only
```
The two starts have the same first twelve golden companion-increment bits, 101011011010. The marked differences are (18,36) in both, but the genuine consecutive-prime gaps are (18,36) and (6,12,36). Thus even one missing adjacency bit changes the actual input while the marked parity and comparison signatures agree. This finite all-prime example is not an all-chamber theorem for actual prime endpoints.

**What remains.** The lower-bound sieve is applied to the endpoints *after* one prime is anchored. It does not turn those endpoints into primes. A Gilbreath proof must use consecutiveness in a way that excludes bad integer histories once the jointly prime endpoints and absence of any intervening prime are both imposed, or else constrain their actual heights; the one-anchor theorem separates that need from generic pseudo-randomness tests.
