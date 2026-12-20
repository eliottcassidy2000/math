# Rule 118 at the dense dimer boundary: exact harmonic and phase

[Littlewood](https://github.com/eliottcassidy2000/math/blob/b1c5832aa7643e1f2b1eda6cfe57f79dce2b7eba/research/littlewood-rule118-clock-complete-mixing-threshold.md) gives a sharp mixing criterion for a→∞. Here a is the number of monomers and k the number of dimers, with the monomer-rooted uniform weak composition k=Σ g_j into a gaps. The winding W=a+Σ floor(g_j/2). These are stationary seam words, not the center trajectory of Rule 30.

Write w=exp(2πi/3) and F=E[w^(W−a)]. For fixed a≥1 as k→∞,
```
F = w^(-k) ((1+w)/2)^a + (-w)^(-k) ((1-w)/2)^a + O_a(k^(-1)).
```
In particular no bounded monomer sequence approaching the all-dimer edge mixes: the absolute value has liminf at least (sqrt(3)/2)^a−(1/2)^a at each fixed a. Consequently, combining with Littlewood's theorem, along a+k→∞ uniform mixing holds exactly when a→∞ and k²/a→∞. This assertion does not classify isolated finite coincidences.

At the intermediate dense scale a→∞, a²/k→λ∈[0,∞), the *relative* asymptotic is
```
F = (-w)^(-k) ((1-w)/2)^a · [exp(i λ/(2 sqrt(3))) + o(1)].
```
The exponential mixing rate is therefore exactly (sqrt(3)/2)^a in magnitude there; a²/k first affects the phase rather than the magnitude. The three probabilities of W−a are 1/3 + (2/3) Re(w^(−j) F).

## Proof by the two named poles

A gap contributes (1+z)/(1−w z²) because a pair of dimers contributes one unit of winding. The untwisted count is D=binom(k+a−1,a−1). The twisted generating function is proper rational, with two poles α=±w. At one pole put u=1−z/α. Its principal part is the singular part of
```
u^(-a) H_α(u),   H_α(u)=((1+α−αu)/(2−u))^a.
```
If h_j=[u^j]H_α, exact partial fractions give the normalized contribution
```
α^(-k) Σ_{j=0}^{a−1} h_j (a−1)_{j,falling}/(k+a−1)_{j,falling}.
```
For fixed a only j=0 contributes to the limit. For a→∞ normalize by h_0=((1+α)/2)^a. With c_α=(1−α)/(2(1+α)), the functions H_α(s/a)/h_0 tend uniformly on each compact s-disk to exp(c_α s), by taking the Taylor series of the logarithm around zero. Thus for fixed j, h_j/(h_0 a^j)→c_α^j/j!. The remaining coefficient factor times a^j tends to λ^j, and is bounded by (a²/k)^j. Cauchy's estimate on any fixed s-circle with radius R>2 sup(a²/k) bounds the whole weighted term by a constant times 2^(−j). Summing establishes exp(c_α λ) for each normalized pole contribution. Since |1−w|=sqrt(3)>1=|1+w| and c_{−w}=i/(2 sqrt(3)), the displayed relative asymptotic follows. Finite pure-dimer a=0 is the separate exceptional parsing case and is not treated as a composition.

Archive echoes: [coherence vs cost](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) motivates keeping phase after the scalar decay has been read; [cyclotomic clock vs cokernel](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) suggests keeping both named poles before quotienting; [the guarded ternary address](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6) is another digit model with a residual clock. None of these transfers a proof about other online rules.
