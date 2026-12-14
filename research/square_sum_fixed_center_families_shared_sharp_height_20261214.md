# Prescribed-center subdivided stars can share the sharp interval

Let C₁,…,Cₖ be any fixed finite family of distinct positive center labels such that **every sum Cᵢ+Cⱼ, including i=j, is nonsquare**. Then the disjoint union of k subdivided r-stars has an induced square-sum embedding with exactly these center labels and height (1+o(1))r². The lower coefficient is one already for a single component. For example, centers 3 and 5 can both be held fixed and the roots can be reused across the two components. This differs from [the shared free-center construction](https://github.com/eliottcassidy2000/math/blob/4d70cbba93b902b6b839102adc74f2e026b38ec8/research/square_sum_shared_interval_many_subdivided_stars_20261214.md), which averages over moving centers. The families here are fixed, not uniform in their labels or size.

## One common density-one port bank

Apply the [balanced-divisor hit theorem](https://github.com/eliottcassidy2000/math/blob/8ae8167166ef4a4171f7dc13e327c6394b207211/research/square_sum_fixed_nonsquare_centers_sharp_coefficient_one_20261214.md) to each of the finitely many positive nonsquares D=Cᵢ+Cⱼ. Its argument uses only that a²−D is irreducible, so D need not be even. Delete roots a with a positive partner b≤a satisfying a²+b²−D=z², including b=a. The same balanced factorization (z−b)(z+b)=a²−D works for equality as well. This deletes density zero by the theorem. Every remaining root t can therefore provide the different port labels t²−Cᵢ without any port–port edges, including across components. Cross-component port equality and extra center–port adjacency would require a difference of squares equal to a fixed nonzero Cᵢ−Cⱼ, so they exclude only finitely many roots. Center–port equality is impossible by the hypothesis.

## Use separate guards for the center sums

Fix a small target loss ε>0 and restrict to εM≤t≤M. For each of the finitely many sums D choose an arbitrarily large odd prime P at which D is nonsquare; such primes exist in suitable reduced classes by quadratic reciprocity and Dirichlet. These guard primes can be distinct. Let G be their product. Choose them all larger than 2/ε and every nonzero center difference, and so large that deleting multiples of any guard costs at most εM+O(1).

For a root t pick a gap h=Gq with q a prime in [Q,2Q], where Q will be fixed before M grows. Use the leaf Cᵢ+B_t with B_t=h(2t+h). This is congruent to Cᵢ at every guard prime. Thus center–center, center–leaf and leaf–leaf contacts are all impossible by the guard for the relevant sum. Port–leaf label equality is impossible by that same guard; leaves from different components cannot coincide since any guard is larger than the nonzero difference of their center labels.

Put R=ceil(4GQ/ε) and let Δ range over the distinct nonzero differences of center labels. We will arrange for almost all eligible t:
1. 2t+Gq has no prime factor ≤R.
2. For every Δ, all prime factors ≤R of Gq(2t+Gq)+Δ come from a fixed finite set of small primes, with uniformly bounded exponents. The resulting bounded factor B is independent of Q and M.

Then the intended contact g(2v+g)=B_t forces g=h and v=t: one has g≤R, roughness gives g|h, and any proper divisor has h/g≥min of the prime factors of Gq, which is >2/ε. Its competing v exceeds M. A foreign port contact instead gives g(2v+g)=B_t+Δ. Again g≤R for large M, but now g divides the bounded small-prime part, so g≤B. For sufficiently large Q this forces v>M as well, since hε/B>2. Identical leaves within a component are ruled out by the unique intended port contact.

## A finite multishift rough-gap lemma

Write ℓ=1+#\{Δ\}. Choose a fixed p₀>2ℓ+2. For p≤p₀ with p∤G, first insist that q be a unit and 2t+Gq be a unit mod p (at 2 this asks that q be odd). For each Δ forbid (Gq+t)²≡t²−Δ modulo p^J. The number of roots of x²=s modulo p^J is at most 4p^(floor(J/2)), uniformly in s; this follows by separating zero from nonzero valuation and lifting the unit square roots. For fixed sufficiently large J these finitely many forbidden sets cannot exhaust the initially allowed unit classes modulo p^J, uniformly in t. That permits the bounded factor B=∏_(p≤p₀) p^(J−1). For a guard p|G the own linear form is a unit because p∤t, and every shifted form is a unit because p∤Δ.

Now fix y>p₀ and larger than the guards and all differences of the shifts. For p₀<p≤y outside the guards, exclude at most 1+2(ℓ−1) residues of q for own and shifted tests, plus q=0. This leaves a reduced class. CRT therefore assigns to each eligible t-class at the finitely many small primes a reduced class q modulo a fixed W. For primes in [Q,2Q] in that class, the fixed-progression prime number theorem gives n∼Q/(φ(W)log Q).

Treat the remaining t residues at y<p≤R as uniform. Except at p=q, one candidate forbids ℓ distinct residues of t, namely
```
t ≡ −(G²q²+Δ)/(2Gq) mod p, with Δ=0 for the own test.
```
At p=q all nonzero shifts are automatically safe and only the own test forbids a residue. Thus the single success density is D₀(1+O(1/Q)), where D₀=∏_(y<p≤R)(1−ℓ/p) is ≫_y(log R)^(-ℓ). In particular nD₀ tends to infinity.

Apart from the two exceptional primes q,q′, the joint success probability divided by D₀² is at most
```
∏_(p>y dividing F(q,q′)) (1+O_ℓ(1/p)),
F(q,q′) = ∏_(Δ,Δ′) [G² q q′(q−q′)+Δq′−Δ′q].
```
Here both shift lists include zero. In the absence of a common forbidden residue the joint factor is ≤1; a common residue forces one displayed bracket to vanish mod p. Any p=q or q′ costs only 1+O(1/Q). For distinct gaps and large Q every bracket is a nonzero integer of size O_G(Q³), as its cubic term dominates the shifts. For fixed q and a prime p>y distinct from q, each bracket is a nonzero quadratic in q′ modulo p. Consequently at most 2ℓ² residue classes of q′ can contribute per prime. For a squarefree divisor d≤√Q in the expanded correction, apply [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) to those ≤(2ℓ²)^ω(d) reduced classes together with q′≡a mod W. Their relative frequency is O((2ℓ²)^ω(d)/φ(d)). Summing the correction weights O_ℓ(1)^ω(d)/d then costs O_ℓ(1/y). For d>√Q use the pointwise bound Q^(−1/2)·O_ℓ(1)^ω(|F|)=Q^(−1/2+o(1)). The diagonal costs O(1/(nD₀)). The normalized variance is therefore O_ℓ(1/y)+o(1) as Q grows. By Chebyshev, choose y and then Q so the bad proportion is less than ε in every one of the finitely many initial t-classes. All conditions after fixing Q are periodic, so the same loss estimate applies in [εM,M] as M grows.

The surviving common root bank has at least (1−3ε)M−o(M) roots and every chart has a distinct, private leaf at each one. Heights are at most M² for large M (leaf labels are O(M) once Q is fixed). Discard entire surplus arms and let ε tend to zero. No uniform bound on the size of G or the threshold for M is asserted.
