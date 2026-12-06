# Four multiplicative laws as readouts of one additive sieve

A continuation of [the October 11 arithmetic-context laws](../arithmetic_context_laws_20261011d.md), [the reversible Goldbach–Lemoine wheel](../context_leaves_prime_weights_and_union_20261011d.md), [the paired mod-six sandwich](../collatz_mod6_20260917_sandwich_bias.md), [prime-factor Ferrers packets](PRIME-FACTOR-FERRERS-THREE-PORTS.md), and [the signed twin-rail wheel](GHOST-COLLATZ-TWIN-RAILS.md). The October note records the exact finite expectations and the classical asymptotic meanings of the requested four symbols. Here the blocks are moved by changing the *readout of a common valuation kernel* rather than assuming independence of actual primality.

## 1. The four unary readouts and a fifth binary one

Uniform x up to X has mean τ(x) asymptotic to log X (Dirichlet), prime probability asymptotic to 1/log X (the PNT of Hadamard and de la Vallée Poussin), mean ω(x) or Ω(x) asymptotic to log log X, and squarefree probability tending to 1/ζ(2)=6/π² (Euler product plus squarefree inversion). The third scale is in the Hardy–Ramanujan / Erdős–Kac family; do not call the mean an Erdős–Turán theorem. For sampling *two independent integers*, 6/π² is also the coprimality density, but this uses a different local event: “not p dividing both,” rather than “p² does not divide one.”

At prime ℓ, let V=v_ℓ(x) in the uniform local model. Its probability polynomial-series is (1−1/ℓ)/(1−z/ℓ). Applying the following readings before multiplying across primes gives:
- read V+1: the divisor-count factor (1−1/ℓ)^(−1);
- read V=0: the prime-wheel factor 1−1/ℓ, inverse to the preceding factor **exactly at each ℓ**;
- read V, or [V>0]: the additive moments 1/(ℓ−1), or 1/ℓ, contributing the log-log scale;
- read V≤1: the squarefree factor 1−1/ℓ².

Prime-wheel roughness is not primality; the unary exact reciprocal identity is between two *local weights*, not between π(X)/X and 1/Eτ.

## 2. Glue two forms, and keep the collision depth

Use two affine forms with ℓ-adic unit slopes. Write h for the valuation of the difference of their roots. Normalizing by unit slopes makes no difference to valuations. Let K_(ℓ,h)(s,t) be the joint generating function of the two nonnegative valuations. When h=0 the roots are distinct:
```
K_(ℓ,0) = 1−2/ℓ + (1−1/ℓ) [(s/ℓ)/(1−s/ℓ)+(t/ℓ)/(1−t/ℓ)].
K_(ℓ,h) = (1−1/ℓ) sum_(0≤j<h) (st/ℓ)^j + (st/ℓ)^h K_(ℓ,0).
```
Before reaching depth h the two valuations are equal. At the shared residue ball of mass ℓ^(−h), divide both forms by ℓ^h: the remaining roots now differ by a unit. For identical roots use the infinite common diagonal. These series describe finite residue readings exactly by retaining the last residue class as an overflow state. Across a fixed set of primes CRT multiplies the joint kernels.

At odd primes, Goldbach (x,N−x), Lemoine (q,N−2q), and a Hardy–Littlewood shift (x,x+N) all have h=v_ℓ(N) and thus the **same entire local valuation distribution**, not just the same number of prime-wheel survivors. The companion Goldbach target 2N or 4N has that same odd-prime profile. None of the identifications preserves the real range or the prime geometry at infinity. In particular the q interval for Lemoine has length roughly N/2, not N. See [Hardy–Littlewood's original prime-sum paper](https://doi.org/10.1007/BF02403921).

At 2, for ordinary prime-wheel survival Goldbach at 2N and Lemoine at odd N both have local density 1/2 (factor 2 when normalized by two single-form half-densities). If switching to joint squarefreeness the correct companion for odd Lemoine is instead **Goldbach at 4N**: N−2q is automatically odd, and q avoids multiples of 4 with density 3/4. At Goldbach 4N, both forms are divisible by 4 precisely at the same residue; density also 3/4. At Goldbach 2N with N odd the two exclusions mod 4 are different, giving 1/2. Thus changing only the reading from primes to squares moves the correct power-of-two matching target.

## 3. An explicit bridge from log log to the Chen budget, not its conclusion

For a finite wheel multiply the K's with variable s tracking the total small-prime multiplicity of the first form and t that of the second. The coefficient [s⁰t⁰] gives the prime wheel. The sum [s⁰t⁰]+[s⁰t]+[s⁰t²] is a literal local prime-or-two-factor budget on the second limb. Derivatives instead give moments; they do not control those three low coefficients. This is why replacing Chen by a squared log-log mean does not work, even in the local model.

More explicitly, at an odd prime not dividing N, condition the first form to be a unit. Then the second is divisible with probability 1/(ℓ−1), and given that it is divisible its exponent has the geometric tail P(V=k | V≥1)=(1−1/ℓ)ℓ^(1−k), k≥1. At an odd prime dividing N a first-form unit forces a second-form unit. Thus the finite Chen proxy has an exact Euler generating polynomial/series with the second-limb small-prime hazard 1/(ℓ−1) away from the target divisors and zero on them. The squarefree-conditioned one-limb hazard 1/(ℓ+1) from October is the opposite tilt. Both tilts recover 1/ℓ at first order, but the finite products differ. The actual theorem that sufficiently large even integers are prime plus P₂ is [Chen's theorem](https://www.sciengine.com/doi/pdf/8663c8f4bb65481c80325a4101d215ac), not an inference from this proxy; by P₂ we mean at most two prime factors counted with multiplicity. On a fixed finite wheel the unsampled primes are still unaccounted for.

## 4. Exact covariance when prime gates and square gates are swapped

For an odd prime ℓ and exponent e≥1, exclude forms divisible by ℓ^e. Two roots coincide modulo ℓ^e iff ℓ^e|N. The two-form survival density normalized by the product of the single-form densities equals
```
A_(ℓ,e)(N)=1+(ℓ^e [ℓ^e|N]−1)/(ℓ^e−1)^2.
```
The average over N locally is 1. Pair two different gates, tracking N and N+h, and put m=min(e,f). The exact local product mean is
```
E[A_(ℓ,e)(N) A_(ℓ,f)(N+h)]
=1+(ℓ^m [ℓ^m|h]−1)/[(ℓ^e−1)^2(ℓ^f−1)^2].
```
Reason: the joint divisibility conditions meet precisely when h is divisible by the gcd of the two moduli, and then one residue class is selected modulo their lcm. This is the transferable operator: the correlation follows the **shallower** gate and the strength remembers both depths. CRT gives the product for every finite wheel.

This also holds as a genuine mean of the infinite normalized singular factors S_e(N)=product over odd primes A_(ℓ,e)(N) for fixed shift h (use N,N+h>0). Factor each local term as c_(ℓ,e)(1+[ℓ^e|N]/(ℓ^e−2)), with c=1−1/(ℓ^e−1)^2. Expand using squarefree odd d with d^e|N. The coefficient a_e(d)=product 1/(ℓ^e−2) is bounded by 3^ω(d)/d. Its sum through X is O((log X)^3) by comparison with the triple divisor function divided by d. In the two-series mean, CRT yields the relevant residue density (zero if not compatible) plus O(1/X) per term; truncating at (X+|h|)^(1/e) and analogously for f makes the accumulated error O((log X)^6/X). The infinite double sum of main terms converges absolutely, since the local deviations from 1 in the unnormalized expansion are O(1/ℓ²). This proves the asserted infinite product without assuming prime-pair asymptotics.

At equal targets this recovers the first moment 1 and the prime-gate second moment product_(ℓ odd)(1+1/(ℓ−1)^3). The *mixed* prime / squarefree correlation is positive at equal targets, strictly negative for shift 1, and at shift h each prime changes sign exactly at ℓ|h, not ℓ²|h. Thus despite being an infinite-target result, it remains a theorem about the arithmetic singular factors, not a theorem about correlations of prime representation counts. This is the proof-level consequence of shuffling the building blocks.

## 5. What can be moved next

A Dirichlet hyperbola cut sums divisor contributions on one limb; Walsh-like exponent readings turn that sum into weighted masks. CRT transports the masks for these pairs even across different slopes at odd primes. A Hardy–Littlewood prediction adds the real integral and a genuine prime correlation input at a growing scale. Chen relaxes the second-limb output budget, but controlling it needs arithmetic on the primes left after the wheel. The easiest meaningful next transfer is to prove growing-wheel error bounds for a weighted squarefree or divisor limb; the mixed covariance above gives an exact normalization to test such an estimate against.
