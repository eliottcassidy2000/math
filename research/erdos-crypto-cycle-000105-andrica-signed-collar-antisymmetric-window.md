# 000105 — signed collars remove the auxiliary phase premise

Cycle 172/223. This is independent analytic number theory. The previous cycles fixed the quarter barrier within a nonnegative compactly supported physical window or added a separate residual-charge assumption. The new construction changes the physical window to a signed minorant with negative outer collars. It does not require any auxiliary lower or residual bound on the zero sums.

## Antisymmetric square derivative
Let f(t)=t²(1−t)²(1−2t) for 0≤t≤1 and zero otherwise. This is antisymmetric about 1/2. Its autocorrelation C(v)=∫f(t)f(t+v)dt is even; its coefficients on 0≤v≤1 in ascending powers are
(1/6930,0,−1/315,0,1/42,−1/30,0,2/105,0,−1/126,0,1/693).
Put W(v)=−C'(v)/v, with continuous value at 0, and W=0 outside [−1,1]. Exact integration gives A=∫f'^2=2/315, D=∫W=1/360 and factorization
W(v)=(1−v)^4 P(v) for 0≤v≤1,
P(v)=2/315+8v/315−2v²/63−11v³/126−4v⁴/63−v⁵/63.
P'(v)<0 for v>2/5 since the first two derivative terms alone sum negatively and the rest are negative. At r=57/125, P(r)=−134659945/19226074218750<0. Therefore W(v)≤0 for r≤|v|≤1.

Set R=1/r=125/57, w(v)=W(v/R)/(RD). Then ∫w=1 and w(v)≤0 for |v|≥1. The physical positive support is contained in the desired Andrica interval even though the signed support extends to |v|≤R. By Cauchy–Schwarz |W|≤A, hence |w|≤A/(RD)<1.05. Fourier K=hat w has derivative
K'(u)=−R²u |hat f(Ru)|²/D ≤0 for u≥0.
As K→0, K≥0. The exact variation is V=π A/(RD)= (16π/7)(57/125)≈3.27444, and 1/V≈.305396. This is a true one-sided gain: the discarded parity sector of cycle 102 is now useful because its physical negative collar allows wider Fourier type without widening the interval in which an actual prime is required. The numerical 57 here is the rational sign-cutoff numerator, not an inference about Moore graphs.

## Effective theorem
Assume RH and for every prime p≥4·10¹⁸, x=p+√p, L=log x, assume
S_x(T)=Σ_(|γ|≤T)x^(iγ)≤(38/125)T
on √x/L≤T≤√x L³ only. Let a=log(1+1/√p). Use the physical weight y^(−1/2) w(log(y/x)/a). If no prime lies strictly between p and (√p+1)², every prime contribution is nonpositive, including endpoints. Only positive prime powers in that interval could contribute; their total is bounded by .000006 as before (the bound on |w| is even smaller). Thus a positive explicit-formula surplus above this cost forces an interior prime.

By evenness the main term is a√x∫w(v)cosh(av/2)dv. Although w is signed, the error from 1 is bounded by ||w||₁(cosh(aR/2)−1), tiny (<10⁻¹⁶ at the cutoff); main >.999999. The signed support sits above p/2, so the trivial-zero terms have geometrically tiny total. The zero sum is again −a²∫ S_x(T)K'(aT)dT. Central cost ≤(38/125)V<.99543.

For low u, ∫f=0 and |hat f(z)|≤|z|∫|t−1/2||f(t)|dt≤|z|/64, using |f|≤1/16. Thus |K'|≤R⁴ u³/(4096D). With T≤√x/L and N_both(T)≤4T log(T+2)+24, low cost <.000001 plus 24a, since R<2.2 and L≥42. For high u, f and f' vanish at endpoints and |hat f(z)|≤128/|z|³ by three integrations by parts: |f''(0)|+|f''(1)|=4 and ∫|f'''|≤124. Hence |K'|≤128²/(DR⁴u⁵). With U=.999L³ and N_both≤.5T log(T+2), high cost ≤128² L/(6DR⁴ U³)<.000001. This leaves ample margin for prime powers and trivial zeros. The verified prefix overlaps the cutoff exactly as in 099. Therefore the stated RH-plus-one-sided assumption implies all Andrica.

The threshold .304 replaces .248 in our purely one-sided positive-support theorem and .28 with an added residual charge. No second premise is needed, but the zero-sum bound itself remains unproved. This does not contradict the previous global optimum for nonnegative physical windows supported in [−1,1]. A signed outer collar is a genuine change of admissible class, using the prime measure's positivity rather than insisting the entire real-space window be nonnegative.

## Fresh links
* [LRC14 Gaussian Beurling–Selberg minorant HYP3130](../05-knowledge/hypotheses/HYP-3130-lrc14-gaussian-beurling-selberg-minorant.md): signed cancellation is essential in the minorant; an absolute envelope need not suffice.
* [A203069 negative dependence of named collars](./shannon_a203069_collars_negative_dependence_20261213.md): outside named collars need not be discarded but can contribute with a controlled adverse sign.
* [Hypersimplex antisymmetric derivative gauge](./hypersimplex-optimal-coordinate-gauges-gradient-rigidity.md): the opposite symmetry sector changes the admissible observable, not just its norm.
* Weil's quorum sector crossover: the sector losing under one projection can win once the physical admissibility constraint is changed.
