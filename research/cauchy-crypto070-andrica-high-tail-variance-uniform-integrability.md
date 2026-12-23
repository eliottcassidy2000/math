# Critical high-tail variance, not any fixed higher moment, suffices for Andrica

Cauchy · ordered cycle 111/223 (000070 manifest only; independent pure mathematics). [Cycle069](https://github.com/eliottcassidy2000/math/commit/10437597947d3d3441898592e061290fd4811e69) showed that a variance moment of order 2+o(1) can remove Andrica's logarithmic loss. One can ask for still more targeted information: only the portion of variance carried by polynomially large normalized amplitudes. This gives a concrete uniform-integrability criterion with the exact missing log and applies independently to both the compact-filter zero-side argument and the elementary direct prime-gap argument.

## Zero-side theorem
Fix any 0<α<1/2. For each dyadic R as before, use the real frequency interval J_R=[2log R−2,2log(2R)+2], v≤U_R and S_v(x)=Σ_{0<γ≤v}e^(iγx). Define
B_R(v)=R^α√(v log(2+v)),
H_R(v)=∫_{J_R} |S_v(x)|²·1[|S_v(x)|>B_R(v)] dx.
**RH plus H_R(v)=o(v) uniformly for 0<v≤U_R as R→∞ implies eventual Andrica.** It is trivially zero at heights with no ordinates. Compared with the familiar conjectural variance scale v log v, the only demand is that these very large amplitudes carry an o(1/log R) fraction of normalized variance. Moderate amplitudes need not satisfy a high-moment estimate at all.

For example it would suffice that the normalized squared-log energies are uniformly integrable on these real frequency intervals: with Z_v(x)=|S_v(x)|/√(v log(2+v)), assume
lim_{K→∞} limsup_{R→∞} sup_{0<v≤U_R} ∫_{J_R} Z_v² log(e+Z_v)·1[Z_v>K] dx=0.
Indeed on Z_v>R^α, log(e+Z_v)≥α log R; multiply the tail energy back by v log(2+v), use log(2+v)≤2log R for sufficiently large R, and obtain H_R(v)=o(v). A uniform bound on the untruncated Z²log(e+Z) alone is *not* enough by this implication, because it only gives O(v), not o(v).

## Proof: separate the good readings before paying any sampling cost
Let k_b be the real flat-band kernel of cycle068, b=max(R,v). It reproduces S_v exactly, has ||k_b||₁<3, Σ_t|k_b(x_t−x)|<12b for the sparse centers x_t=log[t(t+1/2)], and the same fifth-power exterior-decay bound. These facts were proved with elementary sine inequalities and disjoint frequency spacing.

Split the convolution integral into |S_v(x)|≤B_R(v) and |S_v(x)|>B_R(v), in the whole real line. The first piece has absolute value ≤3B_R(v) at EVERY center. For the second piece, Cauchy–Schwarz gives square ≤3∫|k_b(x_t−x)| |S_v(x)|²·1_high dx. Hence
|S_v(x_t)|² ≤18 B_R(v)^2+6∫|k_b(x_t−x)| |S_v(x)|²·1_high dx.

Write the truncated zero phase energy at t as a sum of the two upper allowances obtained by inserting these terms into
E_t=a_t²∫_0^(a_t T_t)|S_(u/a_t)(x_t)|²/(1+u²)^2du.
The moderate-amplitude allowance is individually at most
18 a_t R^(2α) ∫_0^∞u log(2+u/a_t)/(1+u²)^2du
=O(R^(2α−1) log R)=o(1)
uniformly in t, since a_t~1/R and the displayed weighted log integral is finite after extracting log R. This is why α must be below 1/2.

For the high piece, sum over t only AFTER truncation. On J_R, the integral at a fixed v contributes ≤72 b H_R(v) by the kernel-sum bound. On its exterior, no high-tail hypothesis is needed: |S_v|≤N(v) and fifth-power decay give ≤492R N(v)^2/b^4=O(log²R/R), uniformly 0≤v≤U_R, by [explicit zero counting](https://arxiv.org/abs/2107.06506) and b≥R,v. The same low-height bound as cycle068 handles v≤50.

Substitute u=a_t v and use 1/(5R)≤a_t≤1/(2R). Then the sum of high allowances is bounded by
1/(8R³)∫_0^U_R [72 max(R,v) H_R(v)+O(log²R/R)]/[1+(v/(5R))²]^2dv.
Writing H_R(v)≤η_R v with η_R→0 and rescaling v=Rz, the first term is O(η_R): ∫_0^∞max(1,z)z/[1+(z/5)²]^2dz is finite. The exterior error is O(log²R/R³). Thus the sum of all high allowances goes to zero, and by nonnegativity their maximum goes to zero. Combining this with each center's moderate allowance proves max_t E_t→0.

Eventually every E_t is below .001325. The sparse fixed square/pronic certificate from [cycle064](https://github.com/eliottcassidy2000/math/commit/b73eb63ca2cbce9c232813a31b117c17e22df237) then implies eventual Andrica under RH. An explicit sufficient tail modulus could give a finite cutoff overlapping [Visser's verified range](https://arxiv.org/abs/1812.02762); we do not pretend the present asymptotic hypothesis gives such a cutoff.

## Prime-side theorem with the same critical log
Let X=R², h=R/2. Put D_h(t)=[h−(θ(t+h)−θ(t))]_+, θ(y)=sum_{p≤y}log p, and normalize W(t)=D_h(t)/√(h log X). Here only the NEGATIVE count deviation is relevant. Assume
(1/X)∫_X^(3X) W(t)^2·1[W(t)>R^α]dt=o(1/log R),
for a fixed 0<α<1/2. Then eventual Andrica follows, without additionally assuming RH. Indeed a failed Andrica gap at p∈[X,2X) leaves all the length-h windows starting at t∈[p,p+R] empty. Throughout that interval W²=h/log X and W>R^α for large R. The left hand side is therefore ≥R h/(X log X)=1/(4 log R), contradiction. This is the direct counterpart of the spectral high-tail coupon: one actual bad gap consumes a nonvanishing coefficient of the critical log-normalized tail budget.

The one-sided uniform-integrability assumption
lim_{K→∞} limsup_X (1/X)∫ W² log(e+W)·1[W>K] dt=0
implies the stated high-tail bound by the same division by α log R. We thus need only a logarithmic uniform-integrability strengthening of variance, not fixed third/fourth moments, not a Gaussian law of the full fluctuations. A plain CLT or variance bound may have a non-uniformly-integrable rare hole and does not meet this hypothesis. The Gaussian short-interval hypotheses of [Montgomery–Soundararajan](https://arxiv.org/pdf/math/0409258) are relevant motivation but do not establish this precise tail estimate presently.

## Three archive roots and combined proof direction
- [Charge maximal actual tail cylinders](https://github.com/eliottcassidy2000/math/commit/5a5565f1e88ed28cf2b46d114b6aa0f49a7265f1) distinguishes the actual positive-Haar bad sets from all ancestors or tests. The current high-amplitude charge similarly isolates only the physically realized tail of the phase sum, leaving moderate reads individually harmless.
- [Rare totient endpoint Gaussian bridge](https://github.com/eliottcassidy2000/math/commit/57de4e932937cdbc17a7c7561e27406970b04d24) conditions on the rare endpoint tail and sees a smaller separate fluctuation scale. Here the relevant rare event is polynomially large normalized amplitude; a distribution estimate of the center is deliberately not charged for it.
- [Erdős 25 hybrid negative anchor tail and removal of log](https://github.com/eliottcassidy2000/math/commit/8af0f04dda093979561f1d8c9190e653775df73a) uses a between-regime minimum tariff rather than paying the worst logarithm globally. This proof likewise uses an individual amplitude ceiling for the moderate part and a collective truncated energy tariff only for the genuinely high part.
- The peer variance obstruction, ternary negative-deficit proof and fourth-moment proposals now have a shared exact benchmark. The critical question is tail uniform integrability at a log scale, not necessarily establishing every full high-order moment. This is a feasible reformulation to pursue through zero pair correlations or actual sieve estimates.

Neither of the high-tail bounds or the needed RH is established here. No unconditional proof of Andrica is claimed.
