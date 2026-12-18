# Sharp power threshold for marked primorial drift shells

This sharpens the [one-pair effective law](https://github.com/eliottcassidy2000/math/blob/f7d5fc8270dac0fdcb06f36ed384748ea5c9f734/research/gilbreath-shrinking-primorial-shell-power-saving.md) and extends [Euler's fixed marked modulus](https://github.com/eliottcassidy2000/math/blob/6b6c3d7d3a24653af438c4b82dded9d9fd69008c/research/gilbreath-shrinking-shell-marked-exponent-residue-law.md). It concerns wheel phases, not actual prime gaps.

## Statement

Fix positive real weights a_1,...,a_k, k≥2. Let d=k−1, α=(a_1/a_k,...,a_d/a_k), and D(q)=max_j ||q α_j||. Suppose D(q)>0 for q≥1. Write ω=limsup_(q→∞) log(1/D(q))/log q and Θ=1/ω, including 1/∞=0. For fixed prime support use a_i=log p_i. The same Θ works with any pivot: a resonance q a_i/a_k=n_i+O(D(q)) gives n_i a_j/a_i=n_j+O(D(q)), with denominator n_i comparable to q; here n_k=q. Reverse the argument for the opposite inequality. Pigeonholing the d coordinates gives ω≥1/d. For prime logarithms, ω is finite, even by applying [Matveev's two-logarithm lower bound](https://iopscience.iop.org/article/10.1070/IM2000v064n06ABEH000314) to one coordinate, so 0<Θ≤d. At k=2, Θ=1/(μ(log p_1/log p_2)−1), with μ the usual irrationality exponent.

Count e_i≥1 with log c+∑ a_i e_i in (T−h,T], h=T^(−γ), γ>0. If γ<Θ, the count is asymptotic to h T^d/(d! ∏a_i) as real T→∞. The named shares a_i e_i/T and scaled depth (T−log c−∑a_i e_i)/h converge jointly to the independent uniform simplex and uniform interval laws. If γ>Θ, infinitely many such shells are empty. No claim at equality.

**Growing residue bank.** Uniformly in 1≤m≤T^λ and e mod m, the same joint law holds with the count divided by m^k whenever γ+λ(1+Θ)<Θ. On the other side of this strict inequality, for 0≤λ<1 there exist arbitrarily large T with a missing residue class for some m≤T^λ. This is uniformity in every individual residue class, not just total-variation convergence of the pooled bank.

## Proof: the whole support supplies the nonresonant coordinate

First absorb the fixed c into the center. For e'=(e_1,...,e_d) and h<a_k, if e' is in the interior of the projected simplex (e'_j≥0, ∑ a_j e_j≤T), the last exponent is uniquely the floor of T/a_k−α·e'. Thus the count is the visit count for that rotation in a circular interval of length H=h/a_k. The endpoint convention is [0,H). One can initially sum against a smooth product of compactly supported bump functions W(e'/T), and allow the last exponent to be any integer.

Use two smooth periodic bounds for the circular interval, convolving its expanded/eroded versions with a nonnegative smooth kernel of width ε=T^(−β). Their zeroth coefficients are H+O(ε), and all coefficients are O_R(H(1+|q|ε)^(−R)) if ε=o(H). This follows from integration by parts on the rescaled kernel. Choose τ>ω and γ<β<δ<1/τ. For 0<|q|≤T^δ one coordinate has ||qα_j||≥c_τ |q|^(−τ). Discrete summation by parts R times in that coordinate bounds the product exponential sum by
```
O_{W,R}(T^d (1+T||qα_j||)^(−R)).
```
Indeed each finite difference of a sampled smooth factor contributes O(T^(−1)), with O(T) terms, and each summation by parts divides by |1−exp(2πiqα_j)|. Hence the total nonconstant low-frequency contribution is O(H T^d T^(δ−R(1−δτ))), negligible for R large. For |q|>T^δ, use the trivial O(T^d) sum; the tail is O(H T^d T^(β−(R−1)(δ−β))), again negligible. The zero mode is asymptotic to H T^d∫W by a Riemann sum. All bounds are uniform in the starting rotation phase. The argument is also uniform for widths between a constant times T^(−γ) and a fixed small absolute cap; longer bounded intervals can be split.

Approximate box indicators from both sides by smooth products, then the projected simplex or a fixed share orthant by finite unions of boxes. Boxes wholly inside the projected simplex have e_k≥1 for large T; boundary boxes can be bounded from outside by the same weighted count with unrestricted e_k. Their total volume can be made arbitrarily small independently of T. The projected simplex volume is 1/(d!∏_{j≤d}a_j). Replacing the circular arc by a fixed fractional subarc multiplies the limit by that fraction; the share of the last coordinate differs by o(1) from 1 minus the sum of the first d. This proves the joint law.

## Proof: the same small divisor makes real holes

If γ>Θ, choose ν<ω with γν>1 and infinitely many q with D(q)≤q^(−ν). Select T near C q^ν with q(T−log c)/a_k half-integral, adjusting by at most a_k/(2q). Here C>0 is a fixed sufficiently small constant. Every exponent vector near this shell has ∑_{j≤d} e_j≤C' T by positivity of the weights. Thus q∑ a_i e_i/a_k differs from an integer by at most C'TD(q)<1/8, while every point in the shell maps within qh/a_k=o(1) of a half-integer. The shell is empty. This works even when the naive volume grows: if Θ<γ<d the empty shells have an unbounded volume prediction.

## Growing marks and the unmatched facet

For residues use e_i=m f_i+r_i, taking each r_i between 1 and m. The exact new scale and width are U=(T−log c−∑a_i r_i)/m and H'=h/m, with f_i≥0 rather than ≥1; a fixed translation handles this. For m≤T^λ with λ<1, U∼T/m uniformly, and H'≥ const·U^(−ρ) with ρ=(γ+λ)/(1−λ). The unmarked result gives the uniform conclusion when ρ<Θ, with the factor m^(−k) and the same limiting shares. If ρ>Θ, take empty-shell scales U as above for an exponent γ' strictly between Θ and ρ. Take m=1 if λ=0, otherwise m=floor(U^(λ/(1−λ))/2), T=mU+log c, and prescribe all residues zero. Then m≤T^λ, h/m=O(U^(−ρ)), and the empty shell forces that class to be missing.

Lagrange's [exact sign pairing](https://github.com/eliottcassidy2000/math/blob/ad328118dda59fc49a421e5b1fcc2749548f3c46/research/gilbreath-primorial-sign-drift-pairing-exact-facet.md) removes one coordinate (the unmatched cheap side has e_3=1, with 3 the underlying prime). If at least two support primes remain, apply this theorem to the smaller support for the *difference* of sign counts. Its Θ cannot exceed that of the full support, by choosing the same pivot and deleting one coordinate from the maximum D(q). If the inequality between the thresholds is strict, there is an intermediate power-width regime where bulk counts are regular but the sign disparity is exactly zero on infinitely many shells. With a single prime remaining the residual is an arithmetic progression in log height, not a rotation law.

## Integer replay of the hole mechanism

This is a rational toy calibration, not a computation of ω for prime logarithms. Use tick weights (8000022,13999978,22000000); divide by 22000000 to get (4/11+10^−6,7/11−10^−6,1). The center T=200+1/22 puts 11T midway between integers. A shell of width 1/88 is empty, although its volume prediction is 982.588…. The equal-width shell ending at 200 contains 2929 points. Replay:

```python
a, b, c, T, h = 8000022, 13999978, 22000000, 4401000000, 250000
def shell(t):
    ans = 0
    for i in range(1, (t-c-b)//a+1):
        for j in range(1, (t-c-i*a)//b+1):
            z = t-i*a-j*b
            ans += z//c-max(0,(z-h)//c)
    return ans
assert [shell(T), shell(T-1000000)] == [0, 2929]
```
