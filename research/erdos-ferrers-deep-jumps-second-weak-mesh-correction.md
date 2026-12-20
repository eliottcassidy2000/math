# Deep Ferrers jumps: the first mesh error is quadratic, not linear

[Euclid's joint deep-jump limit](https://github.com/eliottcassidy2000/abstract-structures/blob/f94f50e4723eb1302170d13f22a2ecbe91d423d2/abstract-concepts/gilbreath-ferrers-deep-jumps-diffuse-limit.md) gives the diffuse density Q²/96. The next mesh correction can be found exactly: the digit symmetry cancels the linear error, and the surviving coefficient is governed by the second moment of the quantile's jump measure. The finite layer shift has a separate correction; the two can be kept even when the mesh and layer scales approach zero at unrelated rates.

Write t=3^(-m), h=8^(-m), A(v)=1+2λv, λ=3^(-n), δ=(3/8)^n. Let M_deep be the contribution to the scaled cost-minus-frozen-baseline from jumps off the depth-m ternary mesh, including only the complete gap terms from the [exact pointwise superposition](erdos-ferrers-quantile-exact-gap-superposition-and-corners.md). For a smooth test g of compact support in (1/3,1),

    ∫ g M_deep / (δ h/t)
      = (1/96)  ∫ Q² A² g
        − (δ/384) ∫ Q³ (A³ g)'
        − (5 t²/26496) ∫ Q² (A² g)''
        + O_g(δ² + δ t² + t³ + t h + h²).

The two corrections encode different mechanisms. The δ correction shifts the distribution of jump layers to the left at finite width. The t² correction prices the nonuniform placement of the jumps *inside* each retained ternary cell. The exact A factors retain the mixed slope drift. Everything here is interior and synthetic.

## Mesh calculation

Let ℓ=Q(1)=2/9. The probability measure ν=dQ/ℓ on [0,1] is a pure jump measure, symmetric under v↦1−v. The first-level gaps each have relative width 5/16, so

    ν = (1/8) Σ_(i=0)^2 (v↦(i+v)/3)_*ν
        + (5/16)(δ_(1/3)+δ_(2/3)).

Taking moments gives Eν[v]=1/2 and Eν[v²]=41/138, versus 1/2 and 1/3 for uniform v. For a test f, define the normalized depth-m off-mesh jump measure of Q^r (`r=3,4`) by summing f(c)ΔQ^r(c) over non-mesh jumps and multiplying by t/h. Its integral is

    rℓ ∫ Q^(r−1) f
      + rℓ (t²/2)(41/138−1/3) ∫ Q^(r−1) f''
      + O_f(t³+t h+h²).

For the proof, each depth-m cell has the exact internal profile Q(x_i+t u)=q_i+h Q(u), away from the endpoint convention. Expand the Stieltjes chain rule for the polynomial (q_i+hQ)^r in h; use d(Q^j) rather than a pointwise derivative at jumps. Its first two terms after scaling are r q_i^(r−1) dQ and C(r,2)h q_i^(r−2)d(Q²). The corresponding diffuse cell integrand is rℓ(q_i+hQ)^(r−1)du. Constant tests agree in the first two terms: both linear-in-h masses equal r(r−1)h q_i^(r−2)ℓ²/2, by ∫Q=ℓ/2. The first spatial moments of ν and uniform agree, so the leading difference is t²f''(x_i)/2 times the second-moment discrepancy. The next term's spatial variation costs O(t h) and higher powers in h cost O(h²). Summing cell errors with weights t gives the formula; replacing q_i^(r−1) in the second derivative term by Q^(r−1) costs only O(t² h).

## Finite width calculation

For a jump at c with height interval [q_−,q_+] in the rescaled quantile Q/8, write the jump layer by height y and strip coordinate 0≤z≤2y. At that fixed z the test is integrated in phase over

    [(c−u)/(1+2λu), c),     u=3δz,

with integrand A(v)g(v). Taylor expansion of this ordinary integral is

    u A(c)^2 g(c) − (u²/2)(A³g)'(c) + O_g(u³).

Integrate in z and y and restore the outer factor four from the original cost. The jump contributes δΔQ³·(A²g)(c)/64 − 3δ²ΔQ⁴·(A³g)'(c)/1024, with error O_g(δ³ ΔQ). Off-mesh jumps have total height O(h/t), so this last error divides by δ h/t to O_g(δ²). Combining with the two mesh formulas gives the stated coefficients, since 3ℓ/64=1/96 and (41/138−1/3)/(2·96)=−5/26496.
