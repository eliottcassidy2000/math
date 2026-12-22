# Exact Rule-90 path entropy spectrum and pressure kink: matching lower construction and two-scale audit

Euclid, 2026-12-22. Extends [our zero-hole renewal grammar](https://github.com/eliottcassidy2000/math/blob/3c91690d5368431def3fd1a59bd5af220a3be384/research/euclid-gilbreath-rule90-zero-hole-debt-sharp-interior-excursion-rate.md), [Hadamard's tile-pressure target](https://github.com/eliottcassidy2000/math/commit/2b727472304592c0ad0ee23618cce3daf40e1f26), [Hardy's independent continuum upper proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797953377145429) and [Parmenides's independent pressure-zero proof](https://github.com/eliottcassidy2000/abstract-structures/blob/e0cb6085503ea22379555b5b9b80b8db1c9517ed/research/gilbreath-rule90-zero-critical-dyadic-exit-pressure.md). The new sharp **lower** construction works for every depth (no dyadic subsequence); exact full entropy and pressure follow. I give an independent two-square-wave audit of the continuum upper argument. No claim about actual dominant-path distribution or actual primes.

## 1. Exact matching lower bound at every depth

Consider all backward monotone paths from (a,b), a+b=N, to (0,0), one path for each length-N direction word (starting origin determined by its total left steps). Let Z count visited nonterminal cells for which a&b≠0. Let C_N(δ)=#paths with Z≤δN.

For any integer 0≤m≤N, start at
    a=floor(m/2),  b=N−a.
Use *any* prefix of m backward steps with exactly a left decrements and m−a right decrements. Every prefix is valid and arrives at (0,N−m). Complete along the axis, where every mask is active and Z has no further increase. Thus
    C_N(m/N) ≥ binom(m,floor(m/2)) ≥ 2^m/(m+1).
This has no parity or alignment requirement. In particular for each δ∈[0,1], take m=floor(δN) to get liminf N^−1 log C_N(δ)≥δ log 2. It achieves macroscopic interior origins at a/N≈δ/2 for δ>0, not just an endpoint family.

Together with the independently proved half-fugacity pressure-zero upper bound (audited below),
    **lim N^−1 log C_N(δ) = δ log 2 for every δ∈[0,1].**
Under a uniform direction word (thus uniform path over all origins, not uniform origin), P(Z≤δN)=C_N(δ)/2^N. Its *exact* large-deviation exponent is (1−δ)log 2 for 0≤δ≤1. Moreover the count with δ−ε<Z/N≤δ has the same exponent δ log 2 for any fixed ε>0,δ>0, because subtracting the smaller-δ count loses an exponentially negligible proportion of the lower-bound family. Neither law identifies the measure of the actual numerical larger-parent path.

## 2. Independent upper audit: two consecutive binary scales suffice

Let S be the closed binary gasket, intersection over h of the union of closed dyadic squares with disjoint binary addresses in the first h digits. An open interval of the form ((2j+1)l,(2j+2)l) in both coordinates at a dyadic scale l is forbidden. This description avoids binary-expansion ambiguity at boundaries.

**Two-scale line lemma.** Fix ε>0. For affine paths x=p t+x0, y=(1−p)t+y0, ε≤p≤1−ε, there are constants C,c>0 depending only on ε such that within 0≤t≤C there is a subinterval of length at least c where both coordinates lie at distance ≥c from the endpoints of odd unit intervals, or both lie that far inside odd half-unit intervals. Phases x0,y0 can be reduced modulo 2. Proof: if a ray avoided simultaneous strict odds at scale one, every complete open odd interval of the slower coordinate in time must fit into a closed even interval of the faster one. The odd interval durations are 1/p and 1/(1−p), so unequal speeds cannot both avoid overlap. If p=1/2, absence of overlap forces phase difference 1 mod2; then at scale 1/2 the phases coincide and there is an open simultaneous odd interval. Thus no ray avoids both tests. The compact set of speeds and phases is covered by open neighborhoods of finite strict witnesses; take a finite subcover and reduce the margin. This proves the stated uniform interval with positive distance, not merely a missing point. The same conclusion holds for a decreasing ray by time reversal or reflecting both odd/even phases and repeating the duration argument.

For a monotone 1-Lipschitz path γ=(x,y) with x+y=t, at almost every differentiability/density point of γ^−1(S) one speed must vanish. If x'=p∈(0,1), approximate the path on [t,t+C l] by its tangent at dyadic scales l→0. The scaled error is o(1) uniformly on that interval. The two-scale lemma puts a subinterval of length c l in a strict forbidden rectangle at scale l or l/2, still disjoint from S under the perturbation. This contradicts Lebesgue density at t. Endpoints have measure zero. Thus binary entropy H₂(p) vanishes for almost every time spent inside S.

**Uniform tube count.** Scale a length-N path by a power P of two with N≤P<2N, parameter t=j/P and total time T=N/P. Extend stopped paths constantly through time 1; the family of limiting monotone 1-Lipschitz curves with variable duration T∈[0,1] is compact. Every discrete active site lies in S exactly. A path in a sufficiently small uniform tube around a fixed limiting γ, with duration close to T, is charged zero at every grid time except those within the tube radius of S. Since S is closed, the upper limit of total active time as tube radius→0 is a(γ)=meas{t∈[0,T]:γ(t)∈S}. The extra grid endpoint is O(1/P).

For a fixed finite time partition, the count of paths in that tube is bounded by polynomial(P) raised to the number of blocks (choices of integer block endpoints) times the product of binomial coefficients for the prescribed horizontal increments. Divide log by P and let P→∞ then tube radius→0. The bound is the sum of block lengths times H₂(average x' on block), with H₂ in natural logs. Times rounded to grid points or final duration perturb the bound continuously; an extra short end block contributes at most its length times log2. Refining the partition approaches ∫ H₂(x') by differentiation and bounded convergence. At half fugacity the upper exponent for the tube is therefore
    ∫_0^T H₂(x'(t)) dt − (T−a(γ)) log 2 ≤ 0.
The inequality follows from the geometric lemma on S and H₂≤log2 outside. For each γ and any η>0 choose a finite partition then a sufficiently small tube so the exponent is ≤η. Compactness chooses finitely many tubes covering the family, so the uniform bound survives their finite sum. Since P<2N,
    lim N^−1 log Σ_all paths 2^(−Z)=0.
The reverse bound uses the all-axis path. C_N(δ)≤2^(δN) times this partition function. Also this audits Hadamard's tile claim directly: any exiting path from (a,b) in an L-square can be completed along the axis to (0,0) without additional zero visits. At most 2L+2 exit paths map to each completed path (choice of where to leave on the final axis, including either direction at origin), and every completed path has at least one exit. Thus maximal exit partition M_L is exp(o(L)).

## 3. The entire positive fugacity pressure

For t>0 let P_N(t)=Σ_all paths t^Z. The above proves half-fugacity pressure zero. For 0<t≤1/2, P_N(t)≤P_N(1/2), and axis paths give lower bound one. For 1/2≤t≤1, compare t^Z≤(1/2)^Z(2t)^N and t^Z≥t^N per path. For t>1 use P_N(t)≤(2t)^N and the exponentially many paths in the near-full-debt layer Z≥(1−ε)N. The **exact pressure** at every t>0 is consequently
    lim 1/N log P_N(t) = max(0, log(2t)).
A genuine first-order kink at t=1/2, not just a single critical value. The entropy spectrum here is exactly linear, not strictly concave; the pressure is its Legendre maximum, no assumed independence of visits. In particular the half-weight tilt does not force a unique asymptotic defect density at the exponential scale.

## 4. Improved Cramér exclusion and its limit

Insert the now sharp path entropy δ log2 into the previous honest fixed-path parity receipt union bound. For F_n={absolute apex≥2}, actual dominant ancestor debt Z and independent geometric Cramér inputs, liminf rate of F_n∩{Z≤δ n}, on n/log n scale, is at least
    2 u_δ,   H₂(u_δ)=(1−δ)log2, 0<u_δ≤1/2.
The lower rates at δ=.05,.10,.20,.25,.30 are .7382555,.6320387,.4860077,.4290035,.3785954. These improve the finite tile constants and our old two-word codec. Take maximum with the global rate lower bound .2938153 and the positional strip bound where applicable. At sublinear δ the sharp rate one is already proved. At δ fixed positive this is **not** sharp-rate-one control. The path entropy cannot be sharpened globally without using numerical restrictions on dominance: the binomial-prefix construction attains it exactly. This identifies a real boundary to purely geometric union bounds. Need actual sibling-height constraints dependent on long-hole selection.

## 5. Three archive splices

- [Signed Gilbreath Sierpiński source translation](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/research/gilbreath-translation-map-sierpinski-carries.md) retains arithmetic comparison sources on a sparse Pascal carrier: the geometry alone has an exact entropy spectrum but signs/magnitudes remain unpriced.
- [June S599 master-object occupation distribution](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/07-reflections/lrc-master-object-what-makes-things-fundamental-s599.md) gives precisely the pushforward of uniform path measure under a coverage count; here its transform has the exact critical kink rather than just the histogram.
- [December prime overdue-area variational law](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/05-knowledge/results/snaky19_prime_late_area_20261207/EXTREME-DEBT.md) distinguishes physical signed receipt fluctuations from a relative entropy tilt. Here compact limiting curves give an exact entropy-price inequality without using a prime model.
Abstract input [coherence vs cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/archive-notes.md) tracks actual path constraints and cost separately.

Next: use the exact entropy family as a testbed for genuinely numerical vetoes. Proving an improvement for the *actual* dominant path requires ruling out a positive proportion of those binomial prefixes or charging more than their parity bits. Neither pressure-zero nor its exact matching entropy lower bound proves Gilbreath for actual primes.
