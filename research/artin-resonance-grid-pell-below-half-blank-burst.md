# A Pell exception just below half phase buys a square-root number of blanks

The [fixed-phase grid law](https://github.com/eliottcassidy2000/math/blob/462b760b0aa37a37287251fe966e8ed674f40583/research/artin-resonance-grid-opposite-phase-no-blanks-bracket-split.md) gives zero blanks on compact intervals below 1/2. That conclusion is not uniform up to 1/2. For **every sufficiently large positive Pell solution J²−8N²=1**, the exact two-bin cosine grid experiment with B/N² bounded above and below and Bλ=3+O(B⁻¹) has
```
z = B/(3√2 N) + O(1)
```
in every integer optimum, even though θ={√2 N}<1/2. This is a shrinking-window result for the discrete scalar experiment, not a prime-witness or Artin arithmetic assertion.

## The bracket comparison

The Pell solutions are unbounded, for example J+N√8=(3+√8)^j for positive j. J is odd, and j₋=(J−1)/2=floor(√2N). Rationalizing gives
```
θ = 1/2 − 1/(8√2 N) + O(N⁻³).
```
Write x_+=(N/j₋)² and x_−=(N/(j₋+1))²; these are the upper and lower brackets in x. Direct expansion gives the midpoint
```
(x_+ + x_−)/2 = 1/2 + 1/(8N²) + O(N⁻³),
x_+−x_− = 1/(√2 N)+O(N⁻²).
```
For the exact fixed-bin Stieltjes kernel, the continuous maximizer x_* of H is 1/2+ν/N²+O(N⁻⁴), where ν<0 by the [cosine first-order site motion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9f5665d90ee2ecc1e86f63e8361cdb07195576b0/research/artin-stieltjes-finite-frequency-shift-of-blank-threshold.md); a fixed positive normalization of the physical cutoff rescales ν without changing its sign. The polynomial limit of H has zero third derivative, and the exact kernel differs from it by O(N⁻²) in C³. Integrating H′ from x_− to x_+ gives
```
H(x_−)−H(x_+) = (√2)(1/8−ν)/N³ + O(N⁻⁴).
```
Since H is strictly concave with the two sites straddling its maximizer, x_− is the unique grid maximizer. In particular here it is the lower x bracket even though θ<1/2.

## Controlling the near-tied bracket in integer designs

Use the [exact supporting-function argument for the blank burst](https://github.com/eliottcassidy2000/math/blob/d4cb44e5bd105a16f59a70f0733873b916b5c297/research/hardy-artin-resonance-grid-square-root-blank-burst.md) with the winning lower bracket. Its relaxed free blank count is
```
S π₀ − 1/λ = (2B/3)(1/2−x_−) + O(1)
           = B/(3√2 N) + O(1),
```
so the virtual-blank constraint is inactive, and rounding the three quotas produces normalized variance gap O(B⁻²). The supporting-function residual controls b−TMq to O(B⁻¹) and the weighted contact deficit to O(B⁻²). The near-zero exchange excludes all positive reads in a small neighborhood of zero as in the earlier proof; any remaining off-support sites other than x_+ have contact deficit ≥cN⁻², so there are only O(1) such reads. The point x_+ has deficit ≥cN⁻³ by the bracket comparison, so there may be O(N) of those reads. For the residual test, however, replacing each upper-bracket response by the lower-bracket response costs only O(1/N), since both the vector g and the supporting value are smooth; in total they change the normalized information-vector product Mq by O(1/B). After this bookkeeping replacement the three-contact interpolation matrix is uniformly invertible. The actual effective blank mass, merged interior mass, and endpoint mass therefore agree with the relaxed three-contact probabilities to O(1/B), which proves the asserted O(1) error in the physical blank quota.

This isolates the marked observation that survives near half phase: the sign of the *midpoint in x*, not the nearest position in j. The usual Diophantine half-phase separation does not remove the exception; Pell families give it explicitly.