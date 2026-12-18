# Original-mark selection has a factorization-free exact cover reduction

The [period-one mark deletion problem](https://github.com/eliottcassidy2000/math/blob/d7d5a3889362e7efbc559de37025000b3ea8408c/research/tournament-clock-original-mark-compression-set-cover.md) is set cover on the prime divisors of the normalized length. That dictionary does not require factoring a large Dirichlet length. There is a polynomial-time preprocessing that gives the **exact smallest observable prime-incidence universe** by gcds alone, so standard cover algorithms apply on the compressed input.

Let N be the length, S the original marks, g=gcd(N,S), n=N/g, and a_s=s/g. We need a subpanel with gcd(n,a_s:selected)=1. The case n=1 needs no marks. For n>1 put L=ceil(log₂ n) and compute
```
 U_s = gcd(n, a_s^L mod n).
```
For any prime p dividing n, U_s contains its **whole** prime power in n if p divides a_s, and no copy otherwise. This follows since L is at least every exponent in n. In particular U_s is a unitary divisor of n, and the computation uses modular powering, not factoring.

Start with the single factor n. For each U_s, split each current factor x into gcd(x,U_s) and x/gcd(x,U_s) when both are nontrivial. The factors remain pairwise coprime because each cut splits whole prime powers. The final factors are exactly the nonempty **prime-incidence atoms**: primes stay together precisely when they occur in the same original normalized marks. Their number D is at most the number of distinct prime divisors of n. Mark s covers the atoms coprime to a_s. Covering all atoms is equivalent to the original gcd test; this is exact even when some atom is a large composite that never needs factoring.

Consequently greedy set cover gives an H_D approximation with no integer factoring, and a subset DP gives the exact optimum in O(|S|·2^D) mask operations after preprocessing. The preprocessing has polynomial bit complexity since there are at most log₂ n factors and every modular exponent has O(log log n) bits. It does not contradict succinct NP-hardness: D can grow with the input and genuinely encode an arbitrary cover instance.

## Connection to mixed-phase compression

[Gauss's single-period return test](./tournament-clock-mixed-phase-dark-poles-single-period-test.md) uses one anchor per phase plus the gcd of all normalized within-phase spacings. If the selected anchors must stay fixed, the very same preprocessing compresses the remaining physical marks that reproduce that **return gcd**, irrespective of the material period. Keeping that return is sufficient to preserve the dark spectrum; it need not be necessary if the anchors already kill some extra poles. Thus one must distinguish exact optimality for preserving the marked return register from exact optimality for preserving only the surviving spectrum.

For a fully explicit rational path with arbitrary fixed masses, there is also a root-free greedy rule directly on the spectrum: start from the characteristic polynomial of the full physical interval, take gcds with chosen prefix polynomials, and at each step choose the mark that removes the most additional roots by degree. All full Dirichlet roots are simple. The removed-root count is a coverage function on the poles eliminated by the full panel, so ordinary set-cover analysis applies. This does not assert a polynomial-in-log-length algorithm for producing those degree-N polynomials.
