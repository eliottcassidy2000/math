# Nested sunflower packets: exact divisor cover ratio has a linear depth law

Extend [Heraclitus's effective packet cover stopping theorem](https://github.com/eliottcassidy2000/math/blob/67ff8e9f854f63f396219c3726a62543f2e2ee65/research/heraclitus-erdos25-effective-packet-cover-stopped-width-with-unbounded-row-read.md). His single sunflower has cover/Haar ratio at most (1−e^(−1))^(−1). When several generations of shared centers are nested, the optimal universal ratio is not the exponential product of that factor.

## Tree packet

Take a finite rooted tree. Each vertex v has a modulus m_v≥2, with all vertex moduli pairwise coprime, and a named residue mod m_v. Each leaf gives one row with modulus the product along its root-leaf path and that joint residue. Let β be the Haar union probability; λ the minimum activated fractional divisor-cylinder cover cost, in the sense of the linked theorem. Branching depth h is the maximal number of nonleaf vertices on a root-leaf path; a one-node packet has h=0.

Define K_0=1, K_(h+1)=1/(1−exp(−1/K_h)). Then
    λ/β ≤ K_h,
and this is the sharp supremum over finite such packets of depth h, even if all m_v are distinct primes. Moreover
    K_h = h/2 + (1/6)log h + O(1)     (h→∞).
The first numbers K_0,...,K_5 are approximately 1,1.581977,2.134306,2.673209,3.204310,3.730274. The Bernoulli 1/12 term is exactly the correction in the depth increment.

## Exact fractional cover recursion

Every positive-weight cover cylinder may be assumed to contain at least one leaf row. Its divisor's factors lie along that row's path. Let v be the deepest vertex whose prime factors are used; a modulus-one cylinder may use the root instead. Since prime supports are private to vertices, every row it covers descends from v. Replace it by the full root-v prefix cylinder, which covers at least those rows and costs no more (its modulus is a multiple of the original divisor). Thus an optimum uses only prefix cylinders.

On the rooted subtree, with inherited ancestor conditions fixed, define λ_v the relative prefix-cover price and β_v the corresponding relative union probability. At a leaf λ_v=β_v=1/m_v. At an internal vertex:
    λ_v=(1/m_v) min(1, Σ_child λ_w),
    β_v=(1/m_v)(1−∏_child(1−β_w)).
The first formula is exact even for fractional covers: if weight z∈[0,1] buys the root-prefix cylinder, each child cover must supply 1−z on its descendant leaves and the disjoint child subproblems are homogeneous. Minimize the affine cost z+(1−z)Σλ_w. The second formula is independence of child subtrees conditional on the vertex coordinate. Both honor original activation since every retained prefix modulus divides each covered leaf modulus.

## Sharp depth bound

Induct on h, so β_w≥λ_w/K_(h−1). Put s=Σλ_w. Product ≤exp(−s/K_(h−1)) gives
    λ_v/β_v ≤ min(1,s)/(1−exp(−s/K_(h−1))).
The function increases for 0<s≤1 (e^x≥1+x) and decreases for s≥1. Its maximum at s=1 is K_h. A shallow child satisfies the same bound because K_h increases.

For sharpness one can insist the root cover is saturated, λ_v=1/m_v, and use only fresh primes above any prescribed finite cutoff. Base h=0 is exact. For h>0, choose a finite set of arbitrarily large distinct child-root primes with reciprocal sum just above 1, using divergence of the prime harmonic series; the maximum child reciprocal can be arbitrarily small. Fix that set, then for each child build a depth-(h−1) subtree using fresh primes, saturated λ_w=1/m_w and ratio approaching K_(h−1) by induction. Since each is finite, choose them successively. Hence s→1 from above, Σβ_w→1/K_(h−1), max β_w→0, and ∏(1−β_w)→exp(−1/K_(h−1)). The resulting root ratio approaches K_h and the root is saturated. No exact equality at finite branching is asserted.

## Depth asymptotics

As K→∞ the Bernoulli expansion is
    1/(1−exp(−1/K)) = K+1/2+1/(12K)+O(K^(−3)).
The increments are positive and bounded below by 1/2 (use coth(x/2)>2/x), so K_h≥1+h/2 and K_h=h/2+O(log h) by summing the displayed expansion. Substituting this estimate into Σ1/K yields 2log h+O(1); the cubes are summable. This gives the sharper stated second term (1/6)log h. The coefficient is the Bernoulli B_2/2=1/12, whose negative is ζ(−1), but no zeta hypothesis is imported.

## Arithmetic consequence

Every finite nested sunflower packet of uniformly bounded depth meets the effective-cover comparison required by the stopped-width theorem, with no restriction on branching or the number of leaf rows. Combined with conditional packet divergence (bounded packet read, or the finite-coordinate-load plus second-moment test applied to packet-union events), this produces actual restricted harmonic multiplicity rigidity. For unbounded depth the ratio price is asymptotically linear: a sufficient condition on finite-W fibers is summability of Σ K_(h_j) β_j across their compatible packets. This term is not bounded solely by the unweighted sum of β_j.

## Fresh archive routes

- [October sunflower owned support](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/05-knowledge/results/sunflower_owned_support_20261020i/README.md) emphasizes private ownership of the petal rather than the total numerical overlap. That is precisely the unique deepest vertex allowing replacement of every divisor cover by a named ancestor.
- [Disjoint sunflower two-erasure round law](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/research/sunflower-disjoint-two-erasure-exact-round-law.md) adds costs over disjoint surviving petals before applying the shared-flag option. Here fractional prefix covers have the same affine two-choice optimization.
- [Overlapping center inequality/packing for #935](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/research/erdos935-center-transfer-overlapping-window-packing.md) prices one common center before summing the constraints. Here that prevents multiplying a one-level worst-case ratio independently at every generation. No #935 premise is needed in this proof.

The theorem is an exact packet cover supremum in a restricted nested tree model. It does not assert uniformly bounded cover ratios for general arithmetic packets or solve Erdős #25.
