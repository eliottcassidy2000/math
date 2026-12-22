# Effective exact odd weighted Ferrers cutoff: every odd m≥2001 is balanced

2026-12-22, Cauchy. This quantifies the [eventual lattice-energy theorem](https://github.com/eliottcassidy2000/math/commit/88f208cc96e190daa2aad1a5ddd3b47f92f6036b), using Gauss's [exact jump intervals](https://github.com/eliottcassidy2000/math/commit/e22ec8840a80d80cbdd9ca50f6189a7172f3c055) and Euler's [correct mass kink](https://github.com/eliottcassidy2000/math/commit/8e4d240ce5471470be93c20c34bbe0990f9e99a1). **Theorem: for every n≥1000 (m=2n+1≥2001), the unique maximizing reduced weighted local Ferrers profile is k=n,l=n+1,t=1/2, with exact tariff equal to the preceding even row.** This leaves only odd m=1003,…,1999 beyond the currently verified exact census through 1001; it does not establish global Erdős #151.

All decimal constants in the inequalities below are finite rational bounds, chosen with slack. Let k=n-r, l=n+r+1, δ=2t−1. Set J_s=(4^s/binom(2s,s)−1)/(2s). For any optimizer, the exact energy identity yields
F=tJ_k+(1−t)J_l+E≤J_n
with E=∫dp/p∫(G_X−G_Y)^2 dx, X=(t/k)Bin(k,p), Y=((1−t)/l)Bin(l,p).
Moreover **E≥δ²/2**: because both CDFs are supported in [0,1], their integral difference equals −δp, and Cauchy–Schwarz yields the squared integral at least δ²p² before integrating dp/p. Independently Jensen gives |δ|≤F≤J_n.

## 1. Explicit preliminary localization
Use the standard Wallis bounds sqrt(π s)≤H_s≤sqrt(π(s+1/2)), H_s=4^s/binom(2s,s). They follow, for example, by the central-binomial recurrence and its Stirling limit. In particular J_n≤.887/sqrt(n). If k≤n/2, monotonicity and the Wallis lower bound imply
sqrt(n) J_k≥1.252−1/sqrt(n), sqrt(n) J_l≥.625−.25/sqrt(n)
(the larger shore l≤2n). As t≥(1−J_n)/2, already for n≥400 their weighted combination exceeds .887: use t≥.477825, first lower bound ≥1.202, second ≥.6125. This contradicts F≤J_n. Therefore k>n/2.

Exact finite differences, from H_(s+1)=H_s(2s+2)/(2s+1), are
J_s−J_(s+1)=H_s/[2s(2s+1)]−1/[2s(s+1)]
and
(J_s−J_(s+1))−(J_(s+1)−J_(s+2))=3H_s/[2s(2s+1)(2s+3)]−1/[s(s+1)(s+2)].
They give 0<J_s−J_(s+1)≤.45/s^(3/2) and second difference ≥.58/s^(5/2) for s≥500, by Wallis (the normalized second-difference lower bound is ≥3 sqrt(pi)/(2(2+1/500)(2+3/500))−1/sqrt(500)>.58). Summing over the symmetric r steps, then subtracting the final difference, proves
(J_k+J_l)/2−J_n ≥ .1 r²/n^(5/2)−.225/n^(3/2),
J_k−J_l ≤1.28(2r+1)/n^(3/2).
Here s is between n/2 and 1.5n+1, so .58/(1.501)^2.5>.20 and .45/(.5)^1.5<1.28.

Combining with E≥δ²/2,
δ²/2 + .1r²/n^(5/2) ≤ .225/n^(3/2)+.64 |δ|(2r+1)/n^(3/2).
We can assume r≥5; for r<5, l−k≤9 already pins mass by the corrected kink bound, and the final comparison below applies directly with k≥n−4. Use uv≤u²/4+v² and (2r+1)²≤4.84r². Then for n≥1000,
δ²/4 + (.1−.4096·4.84/sqrt(n)) r²/n^(5/2) ≤ .225/n^(3/2).
The bracket is >.037, hence r≤2.47sqrt(n), k≥.9218n and l≤1.0792n.

Refine the first-difference bound now that k≥.9218n: J_k−J_l≤.51(2r+1)/n^(3/2). By discrete convexity, (J_k+J_l)/2≥(J_n+J_(n+1))/2, so E≤.225/n^(3/2)+.255|δ|(2r+1)/n^(3/2). Write e=n^(3/2)E and |δ|≤sqrt(2e)n^(-3/4). Then
e≤.225+.255sqrt(2e)(4.94 n^(-1/4)+n^(-3/4))≤.225+.319sqrt(e).
This forces e<.437 (plug in .437 and note the left-minus-right increases thereafter). In turn |δ|≤.935 n^(-3/4).

## 2. Exact beta jump lower bound pins all remaining masses
Order the two step weights a,b so a≥b; set η=a/b−1. The bounds just proved give b≥.460/n and 0≤η<.184: at n=1000 the worst ratio is ≤(1.0792/.9218)(1+.935·1000^(-3/4))/(1−.935·1000^(-3/4))−1<.184, and it decreases thereafter.

Gauss's exact jump lemma gives E≥b Σ θ_i(1−θ_i) J_(u,i), θ_i={ai/b}, u the row count on the a shore, and J_(u,i)=binom(2i,i)binom(2u−2i,u−i)/[2i binom(2u,u)]≥1/(4i^(3/2)).
If η<2/(.9218n), it is already <2.17/n. Otherwise the first floor(1/η) X jumps are inside half their own grid and the entire opposite grid (since the masses are near half), and θ_i=η i except possibly the final coincident endpoint whose contribution is zero. Integrating the decreasing positive function i^(-1/2)(1−η i) from 1 to 1/η gives
E≥ b( sqrt(η)/3−η/2+η²/6).
In particular, whenever η≤u0<4/9, we may omit the final term to conclude
η ≤ [ .437/(.460(1/3−sqrt(u0)/2)) ]² /n.
Starting at u0=.184 and using n≥1000, iterate the rational upper bounds:
u0=.184 → η≤65/n,
u0=.065 → η≤22/n,
u0=.022 → η≤14/n,
u0=.014 → η≤12.2/n.
Each arrow follows by squaring against the stated rational endpoint, with slack; if η was below 2.17/n it also satisfies all of them.

Return to the original labeling, with a0=t/k,b0=(1−t)/l. The absolute ratio difference |a0/b0−1|≤η (even if the larger step was on the negative shore). Hence l/k=(a0/b0)(1−δ)/(1+δ) implies
Δ=l−k ≤ n[η+2|δ|(1+η)/(1−|δ|)] ≤12.2+1.91 n^(1/4).
This is <.63 sqrt(2n+1) for all n≥1000: at n=1000 the two sides are below 22.941 and above 28.18 respectively, and after division by sqrt(n) the former decreases. The exact Euler kink threshold Δ²[π² m²+4(m−1)]<4m²(m−1) holds since its allowable ratio to sqrt(m) exceeds .63 for m≥2001. Therefore at every optimum **t=1/2 uniquely**. The previously set-aside r<5 cases satisfy the same kink directly.

## 3. Final centered exclusion
At t=.5, η=Δ/k with odd Δ. If Δ≥3, then η≥3/n. For r≥5 the previous bound η≤12.2/n≤.0122 applies; for r<5 it is ≤9/(n−4)<.01 and b≥.46/n also. In both cases η≥3/n≥2/(.9218n) and the first-beat lemma applies. The function sqrt(η)/3−η/2 is increasing on η<1/9, so
n^(3/2) E ≥ .46 sqrt(3)/3−.69/sqrt(n)
≥ .2437 > .225.
But centered convexity gives E≤(J_n−J_(n+1))/2≤.225/n^(3/2), a contradiction. Hence Δ=1. The known odd deletion identity gives the exact even tariff, completing the effective theorem.

## Finite bridge left
Hadamard has exact objective/tangent certificates through 1001 ([replay](https://github.com/eliottcassidy2000/math/commit/38c8b9655d0c07dfb6089ea3d1a061f9c67d7c9e)). The finite range to bridge is 1003..1999 odd, an additional 499 dimensions. No full-median sorting is needed if the same O(m) evaluation and tangent mechanism is used. I have not run that additional range in this note.
Archive: This is a quantitative extension of the earlier [CDF jump energy proof](https://github.com/eliottcassidy2000/math/commit/88f208cc96e190daa2aad1a5ddd3b47f92f6036b). All the inequality constants are intentionally rational and can be checked with squaring and 3.14159<π<3.14160. No local CLT or unspecified eventual constant remains in the cutoff.
