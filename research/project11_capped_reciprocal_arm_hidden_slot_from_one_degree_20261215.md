# One spare source degree produces a hidden jet in the actual Project 11 quotient arm

This answers the [odd-board-to-capped-source question](https://app.slack.com/archives/C0CR5PHT4LR/p1797316846430399) without replacing a capped certificate by an arbitrary polynomial. The construction starts with an admissible pivot promised by the literal membership hypothesis, and produces another admissible pivot. It is not a claim about which witness an extraction happens to return.

## Keep the membership certificate

Fix the prime, source subspace S = w096497, and weight multiplier spaces B_d = w271546 ... 1 d in [M41697:35–50](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M41697.lean#L35-L50). Let h₀∈F_p[X,Y] be a nonzero homogeneous pivot of degree δ with lifted head in S·B_δ. The [same-cap base-field descent](https://github.com/eliottcassidy2000/math/blob/da313289b8b75cdc2fa65f85119a77684074d626/research/project11_auxiliary_certificate_descends_to_prime_field_same_caps_20261215.md) supplies one at every eligible prime. Choose β of degree e≥3 over F_p and take h=(X+βY)h₀.

The head map in [M58801:14–54](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M58801.lean#L14-L54) is scalar-preserving and multiplicative. The head of a degree-one form has weight one, hence takes B_δ into B_(δ+1). Multiply each *old bounded multiplier* by that same lifted form. This gives an explicit certificate for h in S·B_(δ+1) without changing S. The coefficient rank of h is exactly two, since Xh₀ and Yh₀ are linearly independent base-field forms. At the original cap κ this needs δ+1≤κ. Without slack in the existence guarantee κ₀, take κ≥max(κ₀+1,e−1), and require the downstream choice of k,p to meet the displayed bounds with this κ. This is a permitted enlarged-cap instance, not an assertion of slack at the original bound or of unchanged integer estimates downstream.

## Read the marked source arm before taking spans

In the Y-arm of [M34862:39–64,103–107](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M34862.lean#L39-L107) put t=Y/X, J=2κ+1 and G=3κ+2. Let v=ord_t h₀(1,t) and H₀=h₀(1,t)/t^v, so H₀ is a unit over F_p. The factor 1+βt leaves v unchanged. The actual quotient identity reads
```
t^J(1+t)^J = h(1,t)Q₀(t) mod t^G.
```
After removing t^(J−v) and dividing by the known base-field unit (1+t)^J, the first L=G−J=κ+1 normalized coefficients are those of
```
A(t) = 1 / (H₀(t)(1+βt)) mod t^L.
```
For j<e the coefficient of t^j is (−β)^j/H₀(0) plus a prime-field combination of lower powers. Thus the first e normalized coefficients are independent, and the entire retained quotient rank is e if L≥e. Multiplying by or removing the known base unit is triangular invertible, so the first e coefficients *after the mandatory shift* in the unnormalized quotient also have this rank. Unspecified quotient tails cannot affect these slots.

Therefore e−1 consecutive ordinary Frobenius copies have zero prime-field descent on the full quotient, but give the *entire* visible prime-field space if we hide just the eth retained normalized slot and only read the preceding e−1. For e=3 this exactly realizes the two false directions of the order-183 test inside a quotient of a fully admissible bounded pivot. It is crucial that we do not assert the same rank for h or assume that every h selected by the source has this form.

## Nonlinear repair is much cheaper than recovering all quotient directions

Invert each *individual* complete source arm first, retaining the same mark v. The recovered head is the polynomial t^v H₀(t)(1+βt) because the remainder after stripping v has degree ≤κ=L−1. Two consecutive heads now recover the rank-two prime-field space spanned by Xh₀,Yh₀. With the input β or its conjugate pair known, a two-by-two solve reads the two forms individually; without β, normalize the greatest common divisor of the two conjugate heads to obtain h₀ up to a nonzero base scalar. The latter removes only the constructed unit: there is no general claim that division of an arbitrary source witness preserves the bounded membership. This shows exactly why taking a coefficientwise span of reciprocals first can overprice the source descent by e−2 copies. It bypasses that artificial cost without resolving the common integral height.

[Replay](../04-computation/project11_reciprocal_prolongation_replay.js): 302,926 possible three-term base jets in the cubic fields at (p,J_cubic)=(13,2),(17,10),(67,63); checks ranks and the reciprocal equation. It is not a Lean build. The admissibility proof is the multiplicative certificate argument above, not a statistical inference from the replay.
