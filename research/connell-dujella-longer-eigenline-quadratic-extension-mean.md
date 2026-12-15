# One long eigenline reads both depths in the quadratic residue extension

Let W₂(p)=|E(F_{p²})[2^∞]| for the first Connell–Dujella curve, and average over odd good primes up to X. The [whole-field result](https://github.com/eliottcassidy2000/math/blob/2871a6be5ddbee398048d8f87d3f25a2184d3ed4/research/connell-dujella-even-extension-double-pole-and-quadratic-mean.md) gave an unconditional lower coefficient 1/2 against (log₂ log X)². Keeping just the longer marked line yields
$$
\liminf\frac{\operatorname{mean}(W_2)}{(\log_2\log X)^2}\ge16
\quad\text{unconditionally},\qquad
\liminf\frac{\operatorname{mean}(W_2)}{(\log_2 X)^2}\ge\frac23
\quad\text{on dyadic-tower GRH}.
$$
These are lower bounds, not asymptotics.

## 1. Joint depths through a single line and a determinant congruence

On p≡3 mod 4 there is a common integral eigenframe for F, with eigenvalues λ≡1 mod 8 and p/λ≡−1 mod 4; see the [joint curve–twist law](https://github.com/eliottcassidy2000/math/blob/b3d029673a4e556ab0a6a8a127984ecd0a279196/research/connell-dujella-quadratic-twist-and-extension-joint-smith-law.md). Define f=v₂(λ−1) and g=v₂(p+λ). Then W₂(p)=2^(f+1)·2^(g+1). Across that determinant branch, f and g are independent geometric tails from three and two, respectively.

For i≥3,j≥2 write ℓ=max(i,j), m=min(i,j). Let σ=+1 if i≥j and −1 otherwise. Consider the conditions
1. p≡−1 mod 2^m;
2. a cyclic subgroup of order 2^ℓ is preserved by F and its generator has F-multiplier σ modulo 2^ℓ.

These two conditions together are equivalent to p≡3 mod 4, f≥i, and g≥j. For i≥j the first line of the eigenframe fixes the long plus multiplier, and λ≡1 mod 2^i gives g≥j exactly when the determinant supplies p+1≡0 mod 2^j. When j>i use the long minus eigenline and the opposite calculation: p/λ≡−1 mod 2^j implies λ≡−p mod 2^j. The determinant congruence implies p≡3 mod 4 in either case.

There are exactly **two** cyclic subgroups passing the two tests when the event holds. The opposite eigenline has an allowed order-two component since its eigenvalue differs from σ by something of valuation one. Thus the primitive vectors with multiplier σ comprise a unit coordinate on the desired eigenline, and two choices in the opposite coordinate. Quotient by the 2^(ℓ−1) generators of each cyclic subgroup to obtain two, not one. [Exact finite replay](https://github.com/eliottcassidy2000/math/blob/806f4007875f49c5215ae5897d27cc0bcc0030fa/research/connell-dujella-longer-eigenline-quadratic-extension-mean.js) checks 25,360 pairs of depths. This count is not a degree-two prime ideal being miscounted as degree one.

## 2. The correct relative field

At level ℓ, fix an orbit of cyclic subgroups and take K to be a cyclic-subgroup stabilizer field as in the [one-line mean proof](https://github.com/eliottcassidy2000/math/blob/e1318eebc3eb4f5a9ea44fdc9b29c8c4047d5b01/research/connell-dujella-cyclic-line-fields-log-log-12.md). Its degree d is O(2^ℓ). In the stabilizer, keep the joint character map to
`(Z/2^ℓ)^× × (Z/2^m)^×`
given by the line multiplier and determinant. The field F' over K fixed by its kernel is abelian and has degree h over K at most 2^(ℓ+m). Use the label (σ,−1). If this label is not in the image, the orbit contributes no lines. Otherwise the local conjugacy class in F'/K is one element. A degree-one prime of K of this class contributes exactly one named line to the count. Dividing the full line count by two recovers the prime-event count.

The conductor–discriminant argument of the cited one-line proof gives log(D_K Q d^d)=O_E(ℓ d) for the largest norm Q of its relative conductors, independent of h. [Thorner–Zaman, Theorem 1.4](https://par.nsf.gov/servlets/purl/10104902#page=4) therefore gives a uniform relative o(1) estimate in the range ℓ ≤ N=floor(log₂ log X−2 log₂ log log X). Its possible exceptional zero is handled in K or a quadratic extension of K inside the same almost-normal tower as before. Non-degree-one ideals count at most O(d√X). For an orbit with the label, the ratio of this error to Li(X)/h is O(hd·log X/√X); at polylogarithmic levels it is negligible. Summing positive class counts preserves the uniform relative error.

Under GRH for the dyadic division fields, Aramata–Brauer passes GRH to each F'. Use the [relative GRH Chebotarev estimate as in Thorner–Zaman (1-3)](https://par.nsf.gov/servlets/purl/10104902#page=2) for F'/K. Its error relative to Li(X)/h is O_E(hd·polylog(X)/√X), using the tower bound on log D_{F'}. The same estimate covers the degree ≥2 deletion. Hence the joint event has its model asymptotic uniformly when 2ℓ+m≤(1/2−ε)log₂ X. This use of the full relative field degree does not claim a GRH error controlled solely by its base.

## 3. Sum a rectangle of exact depth weights, not a total-depth cap

For every split prime, nonnegativity and geometric summation give
`W₂(p) ≥ Σ_{i=3}^f Σ_{j=2}^g 2^(i+j)`.
After averaging the determinant, the density of each event p≡3 mod 4, f≥i, g≥j is 2^(4−i−j), so its weighted contribution is exactly **16** in the model. The uniform estimates show it is 16(1+o(1)) per cell in the growing regions above.

Unconditionally use the whole rectangle 3≤i≤N, 2≤j≤N, with (N−2)(N−1) cells. This gives coefficient 16. Conditionally put L=(1/2−ε)log₂ X and use the region 2 max(i,j)+min(i,j)≤L. Its area is L²/6 (split by i≥j and integrate 0≤j≤L/3, j≤i≤(L−j)/2); lattice and low-index errors are O(L). The resulting coefficient is (16/6)(1/2−ε)² and tends to 2/3. The quadratic gain is thus not an assumption that the two depths vary independently at fixed determinant. Their coupling is the device that makes the shorter line unnecessary over each prime.


## Exact rectangular cap on the split-prime contribution

There is also a capped statistic with an exact main term, distinct from min(W₂,2^N). On p≡3 mod 4 define
`R_N=min(2^(f+1),2^(N+1))·min(2^(g+1),2^(N+1))`, and put R_N=0 on the other determinant branch. The two factors are respectively `8+Σ_{i=3}^N 2^i 1_{f≥i}` and `4+Σ_{j=2}^N 2^j 1_{g≥j}`. Independence only after the split-residue average gives conditional means 8N−8 and 4N, and thus the exact unconditional Haar average of R_N is **16N(N−1)** for N≥3. The single sums are covered by the same line tests using j=2 and i=3, respectively. At the growing unconditional endpoint N the class relative errors above are o(N⁻²), so the actual prime mean of R_N is 16N(N−1)+o(1). The constant term uses the fixed progression p≡3 mod 4. This gives a directly testable rectangular-cap statistic, not just a lower bound for the unrestricted mean.
