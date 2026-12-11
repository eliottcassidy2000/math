# The first extra wild ramp digit is the Wilson quotient minus two

Extend the [literal cyclotomic marked ramp](https://github.com/eliottcassidy2000/math/commit/5d285284bd52e5e014a47c24884cc29bc70d0e01) by one uniformizer digit. This computes an individual normalized Newton column, not a full Smith presentation at the new depth. Let p be odd, conductor p^a with a≥2, and keep the marked tame-average coordinate W and marked wild generator g=1+p of that note. Write π=ζ−1, λ(Y)=Σ_{j=1}^{p−1}(−1)^(j−1)Y^j/j, and w_p=((p−1)!+1)/p mod p.

At depth T=2p the weight-one normalized ramp ratio is
 κ₁ = π^(p−1)(λ(π)/π)^−1 + (w_p−2)π^(2p−2) mod π^(2p−1).
For weights 2≤ℓ≤p−2 the earlier expression remains valid to precision π^(2p−ℓ). The orbit is still affine at depth 2p. At depth T=2p+1 in characteristic p, the first quadratic term cancels in W itself, while the weight-two column W² has a genuine s²π^(2p) term (on the appropriate sector when p≥5). These are statements in the actual tame coordinate, not toy choices with the same length profile.

For the new digit of W, choose the tame lifts u_r=r+p t_r mod p² of r∈F_p^×. Lucas gives binom(u_r,p)≡t_r mod p. Teichmüller lifting gives t_r≡r q_p(r) with q_p(r)=(r^(p−1)−1)/p. Hence the coefficient of Y^p in the weighted tame average is
 (1/(p−1)) Σ_r r^−1 t_r = −Σ_r q_p(r) = −q_p((p−1)!) = −w_p.
The last equality follows from ((p−1)!)^(p−1)≡1+p w_p mod p². Direct checks for p=3,5,7,11,13,17,19,23,29 obtained W_p = 2,0,2,10,0,12,17,15,11, respectively.

At depth 2p the orbit values satisfy Y_s=π+s(1+π)π^p, since the next binomial term has valuation 2p. Therefore for ℓ>0 set ρ=ℓπ^(p−1)(1+π)W'(π)/(W(π)/π), and the same normalized ramp ratio is ρ/(1+ρ) by comparison with the constant-column convention. We have W(Y)=λ(Y)−w_pY^p mod Y^(p+1) and (1+Y)W'(Y)≡1−Y^(p−1) mod Y^p; the degree-p derivative vanishes. At ℓ=1 the numerator derivative contributes −1 and inverting W(π)/π contributes +w_p to the coefficient at π^(2p−2), relative to the truncated-log quotient. Finally ρ/(1+ρ)=ρ−ρ² mod π^(2p−1), subtracting one more unit at this digit. For ℓ≥2 all three corrections are beyond the required precision.

At depth 2p+1, assume characteristic p at that truncation (e.g. p≥5, or p=3 and a≥3). The second term in Y_s−π is binom(s,2)(1+π)π^(2p). Taylor expansion at π, with W'(0)=1 and W''(0)=−1, gives coefficient binom(s,2)−s²/2=−s/2 at π^(2p), still linear in W's orbit. On squaring there is a new s²π^(2p) from the square of its first variation, and the weight-two linear part coming from 2W(π) has no competing quadratic term at that degree. This explains why the apparent first nonlinear carry depends on which integral weight is marked.
