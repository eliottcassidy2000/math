# Extreme Smith heights: exact seam, width shift by two, and second tail coefficient

Cycle 114/223, archive 000099 (manifest only, independent abstract finite-module probability). This continues the neighboring giant total-mass result and the peer first-hit/marked-hole work. The two conditioning questions have DIFFERENT answers.

Let t=1/p, n≥1,c≥0, λ the Smith partition of an n×(n+c) Haar matrix over Z_p. Write a=λ_1, μ=λ without its first row. Condition on a≥N≥1. Define s=t^(c+1), u=t^(c+3), v=t^(c+5), and
 A(n,c)=(1−t^n)(1−t^(c+2))/[(1−t)(1−t^(n+c+1))].
Let proposal ρ_N be the product of a=N+G, G geometric with P(G=k)=(1−s)s^k, and μ independently from the Smith law of (n−1)×(n+c+1), width c+2. Rank zero means the empty partition.

Then the exact conditional joint law is ρ_N reweighted by g/Z, where
 g(a,μ)=1 if a>μ_1;
 g(a,μ)=(1−t)/(1−t^(m_a(μ)+1)) if a=μ_1;
 g(a,μ)=0 if a<μ_1,
 Z=E_ρ g.
Moreover P(λ_1≥N)=A(n,c)s^N Z, and
 TV = (Z^(-1)−1)ρ_N{a>μ_1}.
Uniformly in n, c, Z=1+O_p(u^N). Thus conditioning on a large MAXIMUM retains original c and shifts it to c+2; conditioning on large TOTAL MASS instead erases c and gives width one (preceding result). These are not interchangeable coarse data.

## Derivation
The Smith partition probability is K(n,c) t^(Σ λ_i'^2+c|λ|)/[Q_(n−ℓλ)∏ Q_mult], K(n,c)=Q_nQ_(n+c)/Q_c. As above, adjoining the largest row a gives Σλ_i'^2=Σμ_i'^2+a+2|μ|. The ratio to the width c+2 residual law is K(n,c)/K(n−1,c+2) times t^((c+1)a)/(1−t^(m_a+1)). Simplify the constants and sum the geometric proposal. This yields exactly A(n,c)s^N g. A(1,c)=1 and all proposals accepted in rank one.

For n≥2, ρ_N{μ_1≥N}≤P(μ_1≥1) = 1−∏_{j=c+3}^{n+c+1}(1−t^j) ≤t^(c+3)/(1−t)≤t/(1+t). Consequently Z≥1/(1+t); all tie ratios g/Z≤1 and only strict giant pairs produce positive excess. Summing them proves the TV formula.

The just-proved tail identity for the residual width gives ρ_N{μ_1≥N}≤A(n−1,c+2)u^N≤u^N/(1−t), establishing the rate uniformly. In particular every large-height excursion is a true independent geometric overshoot plus a two-width-smaller rank, except for one named comparison.

## Second coefficient
For n≥2 the first correction is
 B(n,c)=A(n−1,c+2)(1−s)(u+t)/[(1+t)(1−su)].
Then
 Z = 1−B(n,c)u^N + O_p((uv)^N),
 P(λ_1≥N)=A(n,c)s^N[1−B(n,c)u^N+O_p((uv)^N)].
For n=2 the remainder here is zero.

Indeed the residual's maximum B0 satisfies P(B0≥b)=A(n−1,c+2)u^b[1+O_p(v^b)]. Its tie multiplicity at b≥N is one except for mass O_p((uv)^b): apply the same proposal after peeling its maximum, and use the next-width tail bound. At a=N+k the rejection weight is exactly 1 on B0>a, and t/(1+t) on B0=a with multiplicity one. Thus the conditional expected rejection is
 A(n−1,c+2)u^a[u+(1−u)t/(1+t)] + O_p((uv)^a).
The bracket is (u+t)/(1+t). Averaging with geometric weight (1−s)s^k gives the claimed coefficient and error. In rank two the residual is rank one, so the statements about its maximum are exact and no multiple tie can occur.

Three roots: [quartic-stabilizer cap](https://github.com/eliottcassidy2000/math/commit/9d1076b172a5293dd9f637d8d6d10856104e14be), [prime-wall height-three late-payment fences](https://github.com/eliottcassidy2000/math/commit/e0818051fdfae9dc472b102f2a4cdb57925f6d31), [n=7 phase transition](https://github.com/eliottcassidy2000/math/commit/21887fdb263ac06550964f439369495b3b83d4b2). The new distinction is conditioning on a maximum versus a mass; the latter is a coarser report but surprisingly resets the width. Related to peer geometric XOR merge tariffs and marked Ferrers support; no assertion about prime adjacency or Moore existence.
