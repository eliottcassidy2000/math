# When the smallest primitive-conductor port box sees all zeros without cancellation

The [acute four-port example at conductor 45](https://github.com/eliottcassidy2000/math/blob/1c8eb5cd91e35d2a5c697976606ecc23977d6424/research/dirichlet-grh-four-port-acute-conductor-45.md) has an exact extension in terms of the CRT fiber sizes. Let q>1, let r be the number of distinct prime factors, and let k_j be the fiber sizes from the [exact-conductor projection](https://github.com/eliottcassidy2000/math/blob/60f6dbdf06addc2600905e2f5fdb4c3d2341d54e/research/dirichlet-grh-primitive-port-cycles-and-erasure-threshold.md). Assume k_j≥2 (otherwise there is no primitive sector). Call a real pure-conductor port vector *acute* when the Fourier coefficient of **each** primitive character has strictly positive real part.

**Smallest-support criterion.** An acute bank of size 2^r exists if and only if

    Σ_j (1/2 − 1/k_j) < 1/2.

If this fails and removing **one** summand makes the inequality true, the exact acute budget is **3·2^(r−1)**. More generally choose a set A of two-point axes satisfying the displayed strict inequality on A, and use three points on each remaining axis: the bound is 2^|A| 3^(r−|A|). Always retain the k_j=2 axes in A.

At 45, the fibers 3 and 4 give Σ=5/12 and the acute optimum is four. At 105, the fibers 2, 4 and 6 give Σ=7/12: eight ports can be pure but cannot be acute, while twelve are enough and optimal. For two prime axes the answer is always four or six, including the case of equality in the displayed criterion. These statements are for detecting possible common poles by a single scalar contraction; they supply no cancellation bound for the actual prime counts.

## 1. Any smallest pure bank is a signed box

A pure vector is an array with zero sums along every coordinate line in each CRT coset. Every active axis has at least two occupied slices. A nonempty slice in an axis of an r-grid is itself pure in the remaining directions and has support at least 2^(r−1). Consequently:

- If any axis has at least three occupied slices in a nonzero block, support is at least 3·2^(r−1).
- Otherwise an occupied block has exactly two labels on each axis. Starting with any occupied point, zero line sums force every flip to the other label on each axis, with sign reversed. Thus the occupied block is the whole 2^r box and its values alternate.
- Two nonzero blocks cost at least 2^(r+1).

In particular there is no weight strictly between 2^r and 3·2^(r−1), and a 2^r support is one box. The sum of all primitive Fourier coefficients is φ(q) times the identity coefficient, because the vector is pure. Thus acuteness forces a **positive identity coefficient**, so the smallest box is on the identity coset and contains the identity. Its vector is a positive scalar times the tensor product of (δ_1−δ_(g_j)). The element g_j must generate its cyclic factor of size k_j: otherwise some nontrivial character of that factor annihilates g_j, and extends to a primitive character across the direct product of fiber factors.

## 2. A sharp phase test for the two-point read

For a nontrivial k-th root ζ^a, 1−ζ^a has argument πa/k−π/2 (using the other Fourier convention only negates arguments). Its largest possible absolute value as an **angle** is θ_k=π(1/2−1/k). The phases on the different factors vary independently: unit CRT gives independent restrictions to the cyclic reduction fibers, and every tuple of nontrivial restrictions extends to a primitive character.

If Σθ_j<π/2, each product is acute. Conversely, consider just the choices with each argument ±θ_j. There is a signed sum in (−π/2,π/2): greedily choose the next sign to reduce the absolute partial sum, which stays at most the greatest θ_j<π/2. Now turn the negative signs positive one by one. Every jump is strictly less than π; if the maximum reaches π/2, a visited sum lies in [π/2,3π/2), where the real part is nonpositive. This proves necessity without mistaking the unreduced sum of angles for a principal argument.

On an axis to be repaired, substitute 2δ_1−δ_g−δ_(g⁻¹). Its Fourier value |1−χ(g)|² is strictly positive on nontrivial restrictions, and it uses three points for k_j≥3. Other axes keep the two-point read. This proves the general upper bound and, when one repair suffices, the exact value by the support gap above.

## Why it connects, and where it stops

This combines the [weighted Ferrers port hierarchy](https://github.com/eliottcassidy2000/math/blob/34db960fc41ec66e7158f1d1f6e42bc805ab6da1/research/dirichlet-primitive-ports-all-erasure-budgets-by-ferrers-shadows.md) with [the registered prime-order hexagon and repeated-prime square](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/prime_hexagon_integral_square_20261208/README.md): independent coordinates permit exact tensor factorization, but sharpness depends on retaining their phases. [Neményi's pressure/rotation split](https://github.com/eliottcassidy2000/math/blob/e669c43e18f55e50e88f7bf5230c13bd16deaf96/research/nemenyi-complete-descent-signatures-and-pentagon-ports.md) is another setting where real-part data are a genuine extra condition beyond knowing an operator has a nonzero complex value.

Strict positivity of all primitive Fourier coefficients' real parts prevents the log-derivative poles from cancelling at a shared zero; it does not show that the corresponding prime statistic satisfies a GRH-sized error. Also, an erasure can leave a pure bank but remove identity, forcing the acute criterion to fail. That obstruction is stronger than the existence of some surviving pure test.
