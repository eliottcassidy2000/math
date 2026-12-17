[Source audit in absolute-shtuka main](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b151f57dd2f7cd232ef83e746aeeff35adc79748/research/heraclitus_project_zeros_scale_existence_quadratic_exponent.md).

# Project zeros: the scale-existence exponent can be quadratic

## Source crosswalk
The [reading-edition #1053 change](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/74a39a4e87ff17de06ed5aa47f79eff7f2d0a63e) discusses `exists_admissible_scale_parameters`. Its [module index](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/42c14b6b850563f3ebbe22978c8aaa9965999cd9/Edition/Index/ZeroEstimates.tsv) identifies `P.M03521`. The exact original is [`w883580.w214310`, lines 10–24](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M03521.lean#L10-L24). It packages `w264242` (`RegimeParams`), and supplies the degree-1 and degree-2m instances of `w755899` (`IsAdmissibleModulus`), as defined in [`P.M06398`, lines 15–40 and 94–96](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M06398.lean#L15-L40). The original [`P.M03564.w099663`, lines 26–56](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M03564.lean#L26-L56) calls the theorem once and packages its witness into the exponent (c′+1)κ. In the original proof, G=(βT)^(2000κ), so G^1000 consumes exponent 2,000,000κ by that comparison alone; k=m^(40κ²+40κ+4). These are explicit proof choices, not lower bounds.

## Independent numerical refinement
In the statement of that one scale-existence lemma, keep c=40κ+2. The numerical proof below works with c′=40κ²+3 for every κ≥10, substituting c′ consistently in the hypotheses and the two output modulus thresholds. This is a mathematical reconstruction, not a Lean compilation or a change to the archive.

Write C for the proposed c′, a=40κ², B=βT, E=exp(Lη), W=4m²wd. The gap-top hypothesis and exp(Kη)≤T give W≤B. Cancelling β and using E≥m^C gives the stronger lower bound
`T ≥ 4 m^(C+40κ+4)`.
Together with β≥T^C this gives B≥m^((C+1)(C+40κ+4)). The remaining inherited comparisons used below are B^C≤lo=floor(lo), B^C≤Λ, e≤T^−C, and ℓ≥log Y≥log lo≥C log B. The argument that lo≤Y uses the nonempty weighted prime support, just as lines 62–84 of the original do. Since B≥T≥100 and C≥4000, ℓ≥200; from ℓ^c≤m we recover m≥10^6 without assuming C≥10^6.

Choose
`S=m^(40κ), k=m^a, G=max(m^(2000κ),B^4), h=floor(log_2(m^6))+1.`
This changes only k and G in the witness recipe. The growth budget is paid in two separately bounded terms:
- `(m^(2000κ))^1000≤B^C` follows from C(C+1)(C+40κ+4)≥2,000,000κ. Keep the exponent C on the upper budget rather than charging the entire growth term against B alone.
- `(B^4)^1000≤B^C` follows from C≥4000. Thus G^1000≤Λ and log G≤ℓ, hence log G≤S. Meanwhile G≥S^50 and G≥W^4. Also log S≤ℓ by S≤B^C.
- k=S^κ≤T, so (WS)^κ≤B^(κ+1) and (SE)^κ≤T^(κ+1)≤β (E≤T). In particular (WS)^κ≤lo and ≤Λ, and the required thinness comparison follows from S^κ≤T^C.
- `k(kS)^κ=m^(a+(a+40κ)κ)≤m^(C²)≤β`. Here C≥a and a²≥a+(a+40κ)κ for κ≥10.
- The two width payments and the evaluation payment follow from `2m^(40κ+3)≤m^a`, `6m^(40κ+4)≤m^C≤E`, and `8m^(a+2)≤m^C≤E`. The equality defining wd supplies its lower bound. The hypotheses give η≤m^−40; E>1 forces L≥1; and h gives m^6<2^h≤2m^6.
- (200ℓ)^κ≤ℓ^(2κ)≤m, and each prime log is ≤log Y. Since C≥120κ, S³≤m^C. From T≥m^C and C²≥800κ, the original `τ≤(e/T)^4≤e≤T^−C` gives τ≤S^−20; C²≥30 supplies the stated e cap.
- For every weighted prime P≤Y and either n=1 or n=2m, P^n(WS)^κ≤Y^n B^C. This transfers both modulus lower bounds, and their unchanged log constraints are exactly the other admissibility fields.

For the first bullet, C(C+1)(C+40κ+4)≥C³≥64,000κ^6≥2,000,000κ for every κ≥10. The formula reduces the original exponent from 10^7κ³ to O(κ²) and the receiving `w099663` exponent from O(κ⁴) to O(κ³) at the level of this numerical witness and its statement-level substitution. It does not claim C is optimal. It does not weaken the other independent hypotheses, establish the zero theorem anew, or produce global Frobenius descent.

The useful structural separation is between the multiplicative height imposed by the top-grid guard and the archive's coarse choice of G. Keeping the guard through the inequality for T avoids treating G as a single monomial in the common base.
