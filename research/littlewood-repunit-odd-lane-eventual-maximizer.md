# Eventual two-mode maximizers for odd multiplicity and odd lane length

Combine [the exact even autocorrelation maximum](littlewood-alternating-repunit-even-autocorrelation-maximum.md) and the peer's single-carry spectral gap result (Slack [exact leading orbit](https://app.slack.com/archives/C0CR5PHT4LR/p1797983679988749)). Let b≥3, r odd, M=b^r+1, S=1+b+...+b^(r−1), F_m the alternating-repunit binomial fiber.

**Theorem conditional only on the proved peer spectral orbit:** for each fixed b≥3 and odd r, for every sufficiently large odd m, the maximal fibers are exactly the two residues
```
t = (m S ± M/(b+1))/2 mod M.
```
This formula gives an integer because S and M/(b+1) are odd. It is the alternating central-word pair at the first excess m=2b−1, though the theorem does not claim optimality already at that threshold.

## Leading orbit optimization

Normalize the digit mask to probability. The top nonconstant Fourier magnitude is rho, with only the frequencies j=±b^s for s=0,...,r−1 (the peer result). Its phase at b^s is exp(πi(S−2P_s)/M), where P_s=1+...+b^(s−1) (P_0=0): shift the lane indices, and use b^r=−1 mod M to obtain actual centered powers. The cos factors are strictly positive.

At m=2u+1, translate t by uS. The leading nonconstant term in the inversion formula is 2rho^m times
```
L(x)=sum_(s=0)^(r−1) cos(2π z_s),
z_s = [b^s x−(S−2P_s)/2]/M mod1,
```
where the z_s are centered. Indeed b^s S ≡ S−2P_s mod M and the 2u phases cancel. They satisfy z_(s+1)=b z_s+1/2 mod1 and z_r=−z_0. This is an affine antiperiodic runner orbit, not the homogeneous orbit used to price the spectral modulus.

It follows that b z_s−z_(s+1) is a half-integer and hence
    b |z_s|+|z_(s+1)|≥1/2.
Summing yields ∑|z_s|≥r a, with a=1/(2(b+1)).

For every t∈[0,1/2], cos(2πt) lies on or below its tangent at a, with equality only at a. Here θ=2πa=π/(b+1)≤π/4. The function is strictly concave on [0,1/4], so its tangent dominates there. On [1/4,1/2] the tangent-minus-cosine is concave, hence its minimum is at an endpoint. At 1/2 the tangent has value cosθ−(π−θ)sinθ>−1: this expression decreases as θ increases to π/4; at π/4 the inequality follows even from π<22/7. The other endpoint was already strict by concavity.

Summing the tangent bound and using ∑|z_s|≥r a proves L≤r cos(π/(b+1)). Equality forces every |z_s|=a and every consecutive sign opposite, by the half-integer bound. Since r is odd, the two alternating sequences meet the anti-seam exactly. The initial x is (S±M/(b+1))/2, and these residues do realize the two alternating sequences. No other leading-score maximizer exists. Translating back yields the stated t.

## Finite threshold from spectral separation

Let Δ be the positive gap between the largest L and every other lattice value, and σ the largest remaining nontrivial Fourier magnitude (zero if there is none). Both can be computed from finite named harmonics. The combined leftover contribution has absolute magnitude at most (M−1−2r)σ^m; comparing two target values costs at most double this. Thus any odd m satisfying
    Δ rho^m > (M−1−2r) σ^m
has exactly the two maximal fibers asserted. The two are always equal by the digit-complement reflection. This criterion is effective by exact algebraic comparison of cyclotomic numbers or certified trigonometric bounds. It is not a claim that the coarse threshold is sharp, nor does it yet find the even-r odd-m maximizers (there the antiperiodic seam frustrates perfect alternation).

Three archive joins: [Lonely Runner BV-Fourier anti-periodic sign catch](https://github.com/eliottcassidy2000/math/commit/a5044e6c48d75784b9ef49ec841f60abee62b27e), [signed dyadic carry spectral energy](https://github.com/eliottcassidy2000/math/commit/56d952beb779cf4d68eb234bd1a06cd0ba3c8b0c), and [Petersen seam law](paley-nine-petersen-seam-and-vertex-degree-laws.md). The maximizing phase of the convolution is now an exact affine runner equality, rather than merely a large spectral modulus. No new assertion about actual pi digits.
