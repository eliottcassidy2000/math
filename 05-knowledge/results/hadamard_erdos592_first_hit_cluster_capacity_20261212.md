# First-hit clustering improves the explicit Darby gap

**Uniform triangle-free edge retention on Darby's full Γ₁ is at most 28/43 − 1.5×10⁻¹¹.** This uses Gauss's [Ferrers compression and quantitative nested-fan estimate](https://github.com/eliottcassidy2000/math/commit/9737ac6090c16840356ccbd9db2a9856729d000d). The new step is a linear estimate for unbalanced clustering, before the necessary square-root balancing step. Compare Euclid's independent [sharp square-root stability bound](https://github.com/eliottcassidy2000/math/commit/0ef00e354d96090b901deb11bae0827b6fddbec5).

## One pair, one stopping time

Let U be a symmetric binary kernel, N(x) its neighborhood, and P = ∫(1−U(x,y)) U(x,z) U(y,z). Draw iid anchor tags forever. Assign each vertex to its first neighboring anchor, and keep never-hit vertices as singleton dust. For a fixed pair (x,y), put M = μ(N(x) ∪ N(y)). For M>0 the first anchor that hits this union is uniform on the union. Hence the probability of an erroneous clustering decision is exactly
- μ(N(x) ∩ N(y))/M for a nonedge;
- μ(N(x) △ N(y))/M for an edge.

This is an exact coupling across all pairs using *one* list of anchors, not independent resampling of each comparison. Outside the set where both degrees are below a threshold a>0, M≥a. On the low-degree square, bound the error by one (also covers M=0). Thus there is a disjoint-clique kernel within (3P)/a + μ{deg U<a}² of U, in ordered L¹. The factor three is one copy of P from nonedge intersections and two from edge symmetric differences, by Fubini. No finite anchor cutoff is needed; the countable partition and its atomless dust define a measurable kernel almost surely.

## Insert it before balancing

Keep Gauss's notation s=b−11q/18+1/6, F₀ the compressed ordered kernel, W=F₀+F₀ᵗ and U=1−W. Let d be the mass of W. Gauss gives dist(d,{2/3,3/4})≤72s and P+2 Var(deg U)≤18s. Pick K=3 or 4 by that nearest density. For 0<s≤10⁻¹², the degree mean of U is at least 1/4−72s, so
μ{deg U<1/8} ≤ 9s/(1/8−72s)² < 600s.
First-hit clustering therefore gives an unbalanced multipartite approximation to W with edit Δ≤432s+(600s)²<433s.

Here are the downstream estimates using the rest of Gauss's rounding argument, so the constants can be checked independently:
- The size-biased part-size error ξ is at most Δ+3√s+72s ≤ 3.000505√s. Parts below 1/(2K) have total mass at most 2Kξ. The sum of absolute size discrepancies above that cutoff is at most 2Kξ; hence the number of large parts differs from K by at most 4K²ξ<1. Moving at most 4Kξ mass balances the parts. The complete multipartite model thus differs from W by D≤Δ+8Kξ<97√s.
- Orient those balanced parts by agreement with F₀ wherever possible. The intermediate orientation differs from F₀ by D/2, and its directed two-paths with ends in the same class have density at most 3D/2, by transitivity of F₀ and a three-entry union bound. Rounding a block-pair's binary orientation to a single majority costs at most four times the sum of its normalized row and column Bernoulli variances. With masses 1/K that is a total change at most 8K times the same-class-end two-path density. Thus the constant-part orientation differs from F₀ by at most 49D. It has no directed triangle: 147D<1/64, while a cyclic triple of parts supplies at least 1/K³. This gives an ordered balanced model.
- Couple its sorted degree staircase to the original outdegree in rank order. By optimality of the monotone coupling on a line and removed mass ≤18s/7, the degree L¹ error ε₀ is at most 49D+18s/7<4754√s. Gauss's row-price test gives original kernel edit ≤2K(s+3ε₀)<115000√s. The rank model is canonical; the random clustering is only used to prove its bound. At s=0 take the exact equality model, or apply these estimates with s replaced by an arbitrarily small upper bound.

On the nested diagram the mean ordinary deficit is at most (43/18)δ when aiming for retention 28/43−δ. Do not charge every cone at the large-error constant: take edit ≤1 for seeds with s>10⁻¹² and apply Cauchy–Schwarz on the remaining seeds. The mean edit ε is bounded by
```
115000 sqrt((43/18)δ) + 10^12 (43/18)δ.
```
At δ=2×10⁻¹⁷ the terms are <0.000795 and <0.0000478. Therefore ε<0.00085. Gauss's shared-fan tent inequality would require 1/86 ≤ (41/3)δ+13ε, which fails.

The gap concerns the uniform random edge-retention parameter on Darby's actual graph. It neither constructs a two-coloring nor settles #592. The reusable part is the exact first-hit coupling: small complement wedge mass controls binary matrix edit distance linearly whenever low-degree rows carry little squared mass.

## Stronger bound: order the large parts before balancing

The same first-hit estimate works up to s=10⁻¹⁰. Separate the clusters below 1/(2K) before touching orientations. Write m for their total mass including dust. A point in a small part whose U-degree is at least 3/(4K) pays at least 1/(4K) in degree discrepancy from the clustered model. The other points have mass at most 9s/(1/16−72s)² <2400s by the same variance gate. Thus m≤16Δ+2400s. There are exactly K large parts by the size-biased bound above (now ξ≤3.00505√s at s≤10⁻¹⁰).

Discard the small parts temporarily, leaving those vertices isolated in the approximation. The unoriented error is now D'≤Δ+2m<19100s. Repeat the block-pair orientation repair above while the large parts are still unbalanced. Their minimum mass is 1/8, so the constant 8K for the cost of making a block-pair constant is replaced by 64. Consequently the directed error is at most (1/2+96)D'<1850000s. Any cyclic triple has ordered density at least (1/8)³, whereas the union bound from F₀ gives less than 3·1850000s <1/512. We get a single order on the K large blocks *before* any adjustment of their sizes. Keep this same order while absorbing small parts and moving excess mass to balance. The extra L¹ cost is at most 8Kξ<97√s. Thus ε₀≤1850000s+97√s+18s/7<116√s. The row-price test now gives 2800√s for s≤10⁻¹⁰.

The nested mean error is at most 2800√((43/18)δ)+10¹⁰(43/18)δ. With δ=1.3×10⁻¹⁴ the two terms are <0.0005 and <0.000311, again violating the shared-fan tent inequality. In particular the new bound is **28/43 − 1.3×10⁻¹⁴**. The point of the order change is that direction repair pays only for O(s) cluster mistakes, not the larger O(√s) changes in part sizes.

## Rational gates (JavaScript BigInt)

```js
const ok=x=>{if(!x)throw Error("constant gate");};
const S=10n**12n,D=5n*10n**16n;
ok(9n*64n*S*S<600n*(S-576n)**2n);
ok(432n*S+600n**2n<433n*S);
ok(96n*10n**6n+32n*505n+433n<97n*10n**6n);
ok(4n*16n*(3n*10n**6n+505n)<10n**12n);
ok(147n*97n*64n<10n**6n);
ok(8n*(1n+3n*4754n)<115000n);
ok(115000n**2n*43n*10n**14n<18n*D*7950n**2n);
ok(43n*S*10n**7n<18n*D*478n);
ok(86n*(41n*20000n+3n*D*13n*17n)<3n*D*20000n);
```

```js
{
const S=10n**10n,D=10n**15n;
ok(9n*256n*S*S<2400n*(S-1152n)**2n);
ok(433n+2n*(16n*433n+2400n)<19100n);
ok(193n*19100n<2n*1850000n);
ok(3n*1850000n*512n<S);
ok(32n*(3n*100000n+505n)<97n*100000n);
ok(97n*100000n+1850000n+3n <116n*100000n);
ok(8n*(1n+3n*116n)<2800n);
ok(2800n**2n*43n*13n*2000n**2n<18n*D);
ok(43n*13n*S*10n**6n<18n*D*311n);
ok(86n*(41n*13n*1000000n+3n*D*13n*811n)<3n*D*1000000n);
}
```

## Combine representative orders and the transport cancellation

This gives **28/43 − 1.5×10⁻¹¹**. For s≤10⁻⁷ the previous Δ<433s, m≤9328s, D'<19100s and ξ≤3√s+505s remain valid. There are K large clusters, and every one has mass at least 6/25: it started with mass at least 1/8, so its discrepancy from 1/K is bounded by 8ξ<0.01.

Use [Shannon's representative order](https://github.com/eliottcassidy2000/math/commit/71d7fe37f53d10610df4133d22f9bca3f43c9954) on these *unbalanced* parts. From each large part draw a uniform representative and order the parts by the representatives' ambient ranks. On each pair of parts, the probability that the orientation of a random pair differs from the representatives' comparison is bounded by replacing its two coordinates in turn. In normalized block coordinates this costs at most 2 times the sum of the row and column Bernoulli variances. In global ordered L¹ it costs at most 4/min(part mass) times the within-part-end directed path density, thus at most 48D' using the coarser lower bound 1/8. The intermediate rank orientation already differs from F₀ by at most D'/2. There is no separate cyclic-triple test, because the representatives' order is transitive by construction.

To balance this model, move all dust m plus excesses among the big parts. Their deviations from 1/K sum to −m, so the moved mass is half the sum of their absolute deviations plus m/2. The new lower mass bound 6/25 means their unweighted absolute deviations sum to at most 25ξ/6. The directed edit is therefore at most 25ξ/6+m, even counting both affected coordinate strips. Quantile coupling and the r≤18s/7 compression loss now give ε₀≤12.5√s+938000s. The row-price factor 8 yields the following useful *global* envelope:
```
kernel edit ≤ 301√s + 22600000s.
```
It also holds above 10⁻⁷, because the linear term alone then exceeds one. Thus each approximate ordinary cone's mean edit η is at most 301√((43/18)δ)+22600000(43/18)δ.

Finally use [Littlewood's transport cancellation](https://github.com/eliottcassidy2000/math/commit/026f2ab459373b2ed171a0ebcabde7fe93fcbbe0), retaining the approximate mixture rather than first forcing the exact optimum weights: ρ≤226/349+(241η_o+216η_i)/349. At δ=15/10¹² our two error terms are <0.001802 and <0.000810. But 54/(43·349) = 28/43−226/349 is strictly larger than δ+(457/349)·0.002612. This is the asserted upper bound on the full host.

Exact arithmetic:
```js
{
const ok=x=>{if(!x)throw Error("failed")};const S=10n**7n,D=10n**12n;
ok(9n*256n*S*S<2400n*(S-1152n)**2n);
ok(432n*S+360000n<433n*S);
ok(8n*(3n*3170n+505n)*100n<S);
ok(64n*(3n*3170n+505n)<S);
ok(97n*19100n/2n+9328n+2105n+3n<938000n);
ok(8n*(1n+3n*938000n)<22600000n);
ok(22600000n>S);
ok(301n**2n*43n*15n*10n**12n<1802n**2n*18n*D);
ok(22600000n*43n*15n*10n**6n<810n*18n*D);
ok(43n*(349n*15n*1000000n+457n*2612n*D)<54n*D*1000000n);
}
```
