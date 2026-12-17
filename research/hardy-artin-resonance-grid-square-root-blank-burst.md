# A square-root number of blanks at the old cosine transition

Take two exact cosine Stieltjes bins at fixed h,u>0, with independent unit noise plus a shared offset of variance λ. Allow a physical blank at x=0 and restrict positive reads to the actual resonances x=(N/j)², integers j≥N. Let B be the integer read budget, B/N² stay in a compact subset of (0,∞), and Bλ=3+O(1/B). Write θ={√2 N}. On every fixed closed phase interval inside (1/2,1), **every integer optimum** has
```
z = (2B/(3√2 N))(1−θ)+O(1)
```
physical blanks. Thus for a positive-density family of cutoff indices there are order √B blanks, not merely zero or one. This is an exact discrete scalar observation result. The [double-scaling result for continuous frequencies](https://github.com/eliottcassidy2000/math/blob/0359b1309dafdd010ed0a808dcd6b6898c349509/research/artin-finite-stieltjes-integer-blank-double-scaling.md) keeps the finite kernel motion, but the site rounding studied here is larger. No statement is made about the other phases or the arithmetic Artin estimate.

## The rounded relaxed optimum

Use the normalized regressors F₀,F₁=(x,x²)+O(N⁻²) in C² on [0,1] from [the exact resonance model](https://github.com/eliottcassidy2000/math/blob/fb45ba5d959beab31098b8553b0f572a367658f1/research/hardy-artin-resonance-grid-three-sites-for-two-cosine-bins.md). Include the offset: g(x)=(1,F₀(x),F₁(x)), target b=(0,0,1). A virtual blank of precision 1/λ turns the covariance computation into independent-observation information with total effective count S=B+1/λ, as in [the exact continuous blank theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/13d97e9acd716715286d7f9ce557dc6d6b59cbfb/research/artin-exact-stieltjes-common-mode-blank-threshold.md).

The function H(x)=F₀(x)F₁(1)−F₁(x)F₀(1) is x(1−x)+O(N⁻²) in C² and vanishes at both endpoints. It is strictly concave for large N and its continuous maximizer is 1/2+O(N⁻²). On the stated compact phase intervals the unique grid maximum is at j=ceil(√2 N), since the bracketing sites are on opposite sides and that site is closer by a fixed fraction of the mesh step. Put x_N=(N/j)². The supporting function h_N=1−2H/H(x_N) has absolute value at most one on the grid, with equality only at 0,x_N,1. The signed interpolation weights of g on these three sites for b have signs +,−,+, so the certificate is tight. The free normalized approximate optimum has probabilities proportional to their magnitudes. In particular, since the weights sum to zero and cancel F₀,
```
π₀=(1−F₀(x_N)/F₀(1))/2
   =1/4+(1/2−x_N)/2+O(N⁻²).
```
Its physical blank count is Sπ₀−1/λ. This is positive of order B/N on the phase intervals, so the virtual blank constraint does not bind. Expanding x_N gives 1/2−x_N=(1−θ)/(√2 N)+O(N⁻²). Using S=4B/3+O(1) gives the claimed leading formula already at the relaxed level.

## Why integer optimization changes the count by only O(1)

Round the three physical quotas to integers summing to B, within a bounded distance in each coordinate. Their effective normalized masses change by O(1/B), and the trial excess in normalized variance S·variance is O(B⁻²): on these sites the variance is the sum of three terms w_i²/π_i, with zero first variation at the probability minimizer. All three probabilities stay bounded away from zero and the interpolation weights stay bounded.

For any integer optimum write M for its normalized information (the effective count divided by S), q for the coefficient vector of h_N, and T=bᵀq. Then
```
bᵀM⁻¹b − T²
 = (b−TMq)ᵀM⁻¹(b−TMq) + T²(1−qᵀMq).
```
Both terms are nonnegative; by the rounded trial they are O(B⁻²). In particular b−TMq=O(B⁻¹), since g is bounded. The normalized optimal designs converge to the unique free limiting design on 0,1/2,1: compactness of probability measures and lower semicontinuity of the information cost give a free limiting optimum, and the limiting certificate 1−8x(1−x) has exactly these three contacts with linearly independent rows. Thus M stays nonsingular, and M⁻¹b converges to the limiting Tq.

There cannot be any positive read sufficiently close to zero. With all other reads fixed, moving that one location x changes the variance with sign given by −(g(x)ᵀM⁻¹b)(g′(x)ᵀM⁻¹b). In a fixed small interval at zero this is strictly positive, since the limiting supporting function is positive and decreasing there. The convergence is uniform when moving one physical read, whose normalized effect is O(1/B). Moving such a read to the allowable exact blank strictly improves the design.

For all remaining off-support grid sites, 1−h_N² is at least a constant times N⁻², uniformly on the compact phase interval: at the interior maximum this is the separated bracketing comparison from strict concavity, at 1 it follows from nonzero slope and mesh step of order 1/N, and away from the three contacts from strict separation in the limit. Therefore the bound on 1−qᵀMq implies that only O(N²/B)=O(1) physical reads lie off the certified sites. Their contribution to Mq is O(B⁻¹). The identity b−TMq=O(B⁻¹), together with independence of g(0),g(x_N),g(1) and the known signs, then forces all three effective fractions to differ from the certified probabilities by O(B⁻¹). The physical blank count in every optimum is consequently within O(1) of Sπ₀−1/λ, proving the result. The use of actual blanks rather than very high frequencies is essential to this last conclusion.
