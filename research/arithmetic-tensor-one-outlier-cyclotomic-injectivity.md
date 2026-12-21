# One-outlier leakage: mass three is the arithmetic injectivity threshold

Extend [Shannon's mass-two cyclotomic quotient](https://github.com/eliottcassidy2000/math/blob/8c409942cb45bf92013c621252aec6127cdc2908/research/shannon-arithmetic-tensor-prime-power-cyclotomic-leakage-quotient.md) and the [all-mass one-outlier threshold](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/research/arithmetic-tensor-fourier-leakage-exact-one-outlier-threshold.md). The special abundance of mass-two scalar collisions comes from cyclotomic units. At every larger mass the analogous normalized scalar leakage factors are multiplicatively independent.

**Theorem.** Let N be any odd positive integer, t=m−1≥2, and ζ primitive Nth root. For a nontrivial unoriented character pair {k,−k} define
    F_k = ((t+ζ^k)(t+ζ^(−k)))/(t+1)^2 >0.
Then the F_k over distinct nonzero pairs are multiplicatively independent over Z. Consequently equality of two scalar leakage readouts for a fixed one-outlier mass m≥3 forces equality of the folded counts of every nontrivial pair, with no hidden norm-profile quotient. Trivial characters have F_0=1 and are of course invisible. This holds even for odd N with many distinct prime factors.

## Proof by primitive-prime isolation
Suppose ∏ F_k^{c_k}=1, with integer exponents and at least one nonzero. Choose a pair in the support having maximum root order n=ord(ζ^k), an odd integer≥3. Except t=2,n=3, Bang–Zsigmondy supplies a prime ℓ primitive for t^(2n)−1; equivalently ord_ℓ(t)=2n. In particular t^n≡−1 modℓ and −t has exact order n modℓ, so ℓ∤n and ℓ∤t+1. See [Glasby et al. on primitive prime divisors](https://research-repository.uwa.edu.au/files/21535004/Glasby_et_al_2017_PRIMITIVE_PRIME_DIVISORS_AND_THE_nTH_CYCLOTOMIC_POLYNOMIAL.pdf) for the classical theorem and its sole relevant exception.

In Q(ζ_n) choose a prime above ℓ where ζ^k reduces to −t (ℓ≡1 modn ensures all primitive nth roots are in the residue field; the Galois group transports them). Extend it to Q(ζ_N). At this place, t+ζ^k has positive valuation, and t+ζ^(−k) does not, since n>2. The denominator t+1 has valuation zero.

For any other supported pair of root order n', a factor t+ζ^j could have positive valuation only if its reduction has order n. In residue characteristic ℓ, a root of unity of order n' reduces to one of order exactly the prime-to-ℓ part of n': the ℓ-primary part collapses and the prime-to-ℓ torsion injects. Thus n'=nℓ^e≥n. By maximality of n, e=0; and injectivity of the nth roots implies j=k mod N (or the matching negative factor in the same pair). The valuation of the alleged relation is therefore c_k times a strictly positive valuation, with no other supported contribution. Contradiction.

Remove maximal-order pairs successively. The only possible exceptional residue at t=2 is order3: the unique such unoriented pair has F=(2+ω)(2+ω^-1)/9=1/3. Its integer power equals1 only for power zero. This completes the proof.

## Quantitative arithmetic meaning
At m=2 the factors (1+ζ^k) are cyclotomic units, so norm-fiber and doubling-coset cancellations are possible. At m≥3, the primitive divisor of t^(2n)−1 supplies a private integral valuation for every maximal character-order pair. Larger orders are peeled away first exactly because a prime can collapse its own primary torsion in reduction. This is an actual same-mark local-to-global identity test, with the Zsigmondy innovation supplying missing integral information, not a generic real linear-independence claim.

Example: N31 has 15 nontrivial unoriented pairs. At every m≥3 all 2^15=32768 binary scalar mask costs are distinct. The earlier mass-two quotient gave 32674. The theorem also implies injectivity for weighted integer counts of good factors at fixed mass and distance (after folding actual χ(d) values; if d is not a unit then only its effective order and aggregated counts can be seen).

The result is for the one-outlier comparison family and exact scalar equalities, not robust separation under noisy real observations or arbitrary multiatom defects. The quantitative lower bound on differences of distinct costs and the corresponding actual arithmetic realization are separate targets.
