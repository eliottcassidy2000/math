# Shifted-face descent gives a stricter sieve for Boolean slab harmonics

The [mod-seven triple mark](gauss-halfweight-fifteen-cubic-gauge-mod-seven-triple-mark.md) handles an included coordinate before taking a normalized trace. The [unshifted normalized trace](shannon-normalized-face-prime-power-divisor-gauge-obstruction.md) and [integer polynomial representative](euler-prime-power-gauge-obstruction-without-a-junta.md) give the starting tools. Here varying the number of included names gives an entire **smaller Johnson-slice eigenfunction**, not just one moment. In particular a pure quintic Boolean gauge can occur at odd half-weight only among **7, 15, 21**. This is an exclusion result, not an existence claim for the survivors. The independent [no-cubic theorem at fifteen](erdos-halfweight-fifteen-no-cubic-gauge.md) takes precedence over any hypothetical cubic diagnostic there.

## Shifted-face descent

Let f be an integer-valued, pure-degree d Boolean harmonic on the m-of-2m slice, represented by an integral degree-d multilinear P from the earlier Bier-basis result. Take 0≤a<m, choose any a-set A of included names, and exclude any disjoint (a+1)-set. The residual slice has weight t=m−a on 2t−1 names. Suppose p is an odd prime, p^e exactly divides t, and p^e>2d. Put δ=e−floor(log_p(2d))>0.

For b=1,...,2d, the average of a named monomial in b free variables is (t)_b/(2t−1)_b, with valuation e−v_p(b), since the offsets less than p^e do not alter each other’s valuations in the numerator and denominator. A monomial identifying more free variables than available can simply be omitted. Thus the normalized face mean of P gives P(1_A) modulo p^δ, independent of the omitted names. Apply the same argument to the square after multilinear reduction. Because f²=1, the function
$
g(A)=P(1_A)\pmod {p^\delta}
$
takes values ±1 on the **a-of-2m** slice. In particular each value is a unit. The same trace shows independence of the choice of the integral representative.

On all polynomial values the transposition Laplacian is L=Σ_{i<j}(I−(ij)). It commutes with the evaluation A↦1_A. On the large slice the difference LP−λ_dP vanishes, with λ_j=j(2m+1−j). Its normalized face average therefore says (L−λ_d)g=0 on the smaller slice. Every Johnson Laplacian on that slice satisfies the integral matrix identity ∏_{j=0}^a(L−λ_jI)=0: applying L to an indicator of containment of j fixed names gives λ_j times that indicator plus a combination of the degree-(j−1) indicators. Those nested levels span at j=a. Consequently
$
 p^\delta\mid\prod_{j=0}^a (d-j)(2m+1-d-j)
$
is necessary for the large Boolean gauge.

An easy clean exclusion occurs when p>2d and d>2a+1. Here d−j is nonzero modulo p, and 2m+1−d−j≡2a+1−d−j is strictly negative with magnitude less than p. So no term is divisible by p. The unshifted a=0 test is one end of this argument; a=1 already gives a genuinely new neighboring-half-weight obstruction for d≥4.

## Application: degree five

The earlier normalized unshifted test requires every prime-power factor of odd m to be ≤10. Hence m divides 3²·5·7=315; keeping m≥5 yields 5,7,9,15,21,35,45,63,105,315. For a=1 and d=5 use respectively p=17,11,31,13,157 at m=35,45,63,105,315. Each divides m−1 and exceeds 10. These five rungs are excluded, leaving five odd candidates before the parity test. The [Pascal ceiling](hardy-odd-hypersimplex-boolean-gauge-pascal-ceiling.md) eliminates 5 and 9: respectively a fixed 3-set has 21 five-set extensions, and a fixed 3-set has 5,005 nine-set extensions. A pure quintic gauge would have zero sign sum on each of those odd-size faces. Thus only **7, 15, and 21** remain.

At the independently excluded cubic m=15, this formal transfer explains why the p=7 one-hot mark is constant: λ₃ reduces to zero on the one-name slice and 30 is invertible mod 7. There was also a distinct p=13 two-name test (a=2). Its hypothetical sign word on pairs would satisfy Lg=6g mod 13. Summing over incident pairs commutes with all transpositions and projects to the one-name slice, with Laplacian eigenvalues 0 and 30 (neither is 6 mod 13). Its row sums would vanish mod 13, so the negative-edge graph would have only degrees 8 and 21: each vertex sums 29 signs and the only odd multiples of 13 in that range are ±13. This illustrates that the choice of shift changes the symmetry structure retained, even when the shift alone cannot close a rung.
