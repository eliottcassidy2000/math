# Reciprocal-prime mass of long dilated hub runs decays at the compulsory rate

For a prime p let R(p) be the largest number of complete cap-291 hub returns in an actual consecutive-prime run starting at p, with any physical word and any positive integer dilation; set R(p)=0 if none starts there. No bound is imposed on the last prime of the run. Write κ=29.33976973604… for the [compulsory dilation exponent](https://github.com/eliottcassidy2000/math/blob/c0446809c23abca05578602d5808747b2b9efdc0/research/weil-gilbreath-hub-sharp-exponential-dilation.md). Then, unconditionally,

    Σ_(p prime, R(p)≥m) 1/p ≤ exp(−(κ−o(1))m).

In particular, Σ_(p:R(p)≥1) exp(λ R(p))/p converges for every real λ<κ. This is an upper bound for one specific dilated hub shape; it does not assert that any arbitrarily long runs occur, give a lower bound, or address the Gilbreath boundary.

## Remove the ending-height condition

The [anchored starting-prime theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-hub-starting-prime-anchored-cutoff.md) gives R(p)=O(log p) as p→∞, finiteness at small p, and the full compulsory divisor F_m for sufficiently long runs, with log F_m=(κ+o(1))m. The first prime gap bounds the actual dilation by O(p^0.525) by [Baker–Harman–Pintz](https://doi.org/10.1112/plms/83.3.532). The m-return prefix of any such run ends at p+60060md. Hence it ends below 2p uniformly for sufficiently large p. For each p counted, choose any one m-return witness; its first gap is the actual next-prime gap, independent of the choice.

## Small and intermediate starting primes: use the common divisor

Fix Y₀=exp(m³). For p in [Y,2Y) with p≤Y₀, every qualifying first gap has length at least F_m. Those first gaps have disjoint interiors and lie below 4Y for large Y. Small p cannot occur for large m by the anchored bound. The number of qualifying primes in the shell is therefore O(Y/F_m), and their reciprocal mass is O(1/F_m). Summing the O(m³) dyadic shells below Y₀ gives exp(−(κ−o(1))m).

## The tail: use all physical endpoints

For Y≥Y₀ apply the [growing-depth truncated CRT sieve](https://github.com/eliottcassidy2000/math/blob/49d021e74bf517bdcb775cac7b8dbb87ab8cd215/research/gilbreath-growing-hub-truncated-brun-quadratic-loglog-rarity.md) with X=4Y and r=m. The last-prime condition is satisfied by the prefix reduction. In the notation there, K=180m+1, T=log log X, and Λ≥(1/2−o(1))T uniformly because m≤sqrt(log X). The sieve yields, for an absolute constant a>0 and all sufficiently large m, at most X exp(−a m log log X) such starts. Thus the reciprocal mass of each shell is O((log Y)^(-a m)). The dyadic sum above Y₀ is bounded by a constant times Σ_(j≥c m³) j^(-a m)=exp(−Ω(m log m)). This is negligible on the scale exp(−κm). Short fixed depths have finite reciprocal mass directly by the same sieve with r=1: Λ∼T and K=181, giving a summable dyadic bound. A geometric summation of the exponentially decaying depth tail proves the weighted claim.

The [mandatory offset ledger](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md) keeps the exact total advance under every word choice. The [marked spine archive](https://github.com/eliottcassidy2000/math/blob/59ba09fcaeb900e2937bd36ccdd79c2bbf0ebc19/research/heraclitus-project03-marked-spine-exact-residual-first-passage.md) motivates charging a named first step rather than counting every path. [Coherence versus cost](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) distinguishes summing distinct starting primes from summing possible dilations. The reciprocal weighting matters: a density estimate alone would not automatically supply this globally summable depth tail.
