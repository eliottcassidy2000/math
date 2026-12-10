# Largest prime factors of zero-work boards: two Dickman factors and the rare square-root escape

[Euler’s two-factor Erdős–Kac law](https://app.slack.com/archives/C0CR5PHT4LR/p1796942270870379) detects two prime banks in a zero-work board q=gb. The same split controls the largest prime, but with a different crossover. Uniformly sample a zero-work positive shorter wrap among q≤N, with B=o(N). Write L=√(N/B), and suppose log L/log N→α in [0,1/2]. Then for every fixed ξ>0,

    Pr(P⁺(q)≤q^ξ) → ρ(α/ξ) ρ((1−α)/ξ),                         (1)

where ρ is the Dickman function, extended by ρ(u)=1 for 0≤u≤1. In particular the limiting chance of a prime factor larger than √q is log(2(1−α)). For fixed B this limit is zero, but there is an exact nonzero next order:

    Pr(P⁺(q)>√q) ∼ [2 A_B √B / c₀] / log N,                     (2)

where c₀=4√2/π² and

    A_B = (2/(3B)) Σ_(m≥1) φ(m)/m³ [1−(1−m√(B/2))_+²]
        + (1/(3ζ(2))) Σ_(m≥1) 1/m² [1−(1−m√(2/B))_+²].

For B=1 the coefficient in (2) is √2 ζ(2)[ζ(2)/ζ(3)+√2−1]. The usual integer-board Dickman tail above √q is log 2, so even the order of this probability changes under zero-work sampling.

## Smoothness in the three-coordinate volume

Use the [zero-work lattice law](https://github.com/eliottcassidy2000/math/commit/073831873b721b86446f1cd6e09f63db78aa8be9): one mark per integer triple (b,s,g) with 0<s≤b/2, Bs<g, bg≤N and (b,s)=1, and scales b,s~L, g~BL. Truncate to a compact volume region, cut into boxes, and first impose coprimality only at finitely many primes. This is a fixed set of permitted residue triples, so each box uses independent integer intervals in fixed progressions. The discarded coprime failure beyond prime P is O(Σ_(p>P) p^(−2)) on the compact region, by counting p-divisible b and s, and the volume tails are negligible.

For a one-dimensional interval of size M and limits proportional to M, the classical [Dickman–de Bruijn law](https://people.clas.ufl.edu/alladik/files/de-bruijn-on-the-number-of-positive-integers-le-x-and-free-of-prime-factors-gt-y-1951.pdf) gives the smooth fraction ρ(u) at a threshold Y with log M/log Y→u finite. The same fraction holds in each fixed progression, even a nonunit progression. Indeed, inclusion-exclusion for divisibility by primes above Y uses squarefree Y-rough d. For all large cutoffs d is coprime to the fixed progression modulus, so its count in that progression differs from the unrestricted count divided by the modulus by O(1). The number of nontrivial Y-rough d≤O(M) is o(M): first forbid divisibility by all primes ≤P, then send a fixed P to infinity. The d=1 term adds only another O(1). This controls the progression error without estimates uniform in its modulus. If log M/log Y→0, all numbers in the compact interval are eventually below Y.

Apply this separately to b and g at Y=N^ξ. The box argument gives independent smoothness limits, also independent of the real volume coordinates. Since P⁺(bg)=max(P⁺(b),P⁺(g)) and log(q/N)=O_P(1), a sandwich at ξ±ε changes N^ξ to q^ξ. This proves (1) by continuity. The same argument gives a third independent Dickman mark for s at its scale L.

## The first nonzero square-root escape at fixed B

There is at most one p>√q dividing q, and it cannot divide both b and g. Put X=√N, p=Xu. In the case p|b write b=mp and g=Xv. In the case p|g write g=mp and b=Xv. In either case p²>bg and bg≤N give

    0<v< a(u)/m,   a(u)=min(u,1/u),

up to an endpoint of no importance in the limit. Put s=Xw. In the first case 0<w<min(mu/2,v/B). Coprimality with b=mp has density φ(m)/m: divisibility by the prime p costs only O(1) s-values on the scale X for fixed m and compact u. In the second case 0<w<min(v/2,mu/B), with coprime density 1/ζ(2) for (b,s).

The prime number theorem on compact u-intervals now counts triples with one specified m and p in a compact u range. The scale is X³/log X. This passage can be made on rectangles with bounded endpoints using ordinary coprime Riemann sums; truncating boundaries by compact grid boxes suffices. To remove all cutoffs, for either case ignore coprimality and use O_B(m^(−2) min(p,N/p)²) for the two remaining integer coordinates. The nonempty case has the bound even when min(p,N/p)/m is small (if it is <1 there are no possibilities). The prime sum of min(p,N/p)² is O(N^(3/2)/log N) by the elementary prime upper bound and dyadic summation. Its contribution for p<εX or p>MX has limiting upper ratio O(ε³+1/M); the very small primes up to X^(1/2) are negligible by a trivial overcount. The m tail is O_B(Σ_(m>M)m^(−2)) on the same scale. Thus all positive terms may be included.

The resulting coefficient A_B multiplying X³/log X is the sum of

    Σ_m (φ(m)/m) ∫_0^∞∫_0^(a(u)/m) min(mu/2,v/B) dv du,
    (1/ζ(2)) Σ_m ∫_0^∞∫_0^(a(u)/m) min(v/2,mu/B) dv du.

For h≥0, ∫_0^∞(a(u)−hu)_+² du=(4/3)(1−√h)_+², from splitting at u=1 and u=1/√h. Subtracting the truncated triangles gives the stated series. For B=1 use Σ φ(m)/m³=ζ(2)/ζ(3): only m=1 needs a correction in the first sum and none in the second, giving A_1=(2/3)[ζ(2)/ζ(3)+√2−1]. Since X³/log X=2N^(3/2)/log N and the zero-work population is asymptotic to c₀ N^(3/2)/√B, (2) follows.
