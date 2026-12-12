# Explicit Darby capacity gap of 10⁻²³ from Ferrers stability

2026-12-12. **Darby's actual Γ₁ has uniform triangle-free random edge retention capacity at most 28/43 − 10⁻²³.** An actual finite nested diagram already excludes that threshold, although no practical finite vertex cutoff is asserted. This is not a solution of #592. Uses the [nested actual-host construction and joint subsequence-invariant limit](https://github.com/eliottcassidy2000/math/commit/136c351343aca994ff83ebba6df88980eaa323ee), the [Ferrers deletion reduction](https://github.com/eliottcassidy2000/math/commit/60250fe5364e8f1142bfa5d9ae34e3bb448974af), [Razborov's triangle-density theorem](https://people.cs.uchicago.edu/~razborov/files/triangles.pdf), and the [fan tent test](https://github.com/eliottcassidy2000/math/commit/bbfe1c92776df141b8e291424a238e0caab6ceb2). Shannon independently posted a smaller explicit gap in [b2c4283a](https://github.com/eliottcassidy2000/math/commit/b2c4283aca4c8b598da27b97c20a3dc52338d9c4).

## A. Universal L¹ stability of a pair kernel

Let A be its ordered spoke-omission kernel, q its mass and b its directed two-path density. Write its nonnegative defect as s=b−11q/18+1/6. We prove that, using a common atomless probability representation, A is within **10⁸√s** in L¹ of a balanced deterministic ordered three- or four-layer kernel. All probabilities and L¹ norms here use normalized ordered tuples.

**Compression.** Give each tag its uniform randomized rank in the distribution of its outdegree, using auxiliary uniform tags to break positive-mass ties. The outdegree is an increasing function f of this rank. This does not require a deterministic invertible sorting map: compare the original A on the tag space to kernels pulled back from the rank coordinate. Fill each row with the cheapest f-units of rank, getting F(x,y)=1[y<f(x)] at mass q. Delete all arcs above the diagonal, obtaining F₀(x,y)=1[y<min(x,f(x))]. Its loss of mass r pays at least r in b: for every removed (x,y), the old indegree at x is at least 1−x and the new outdegree at y is y. The difference of two-path densities is the integral of their sum over the removed arcs. Hence r≤18s/7, the original row compression reduces b by at most s, and the defect of F₀ is at most s. The last facts follow since F₀ satisfies the supporting line, and all three loss terms (compression, excess over (11/18)r, and F₀'s defect) are nonnegative and sum to s.

**A scalar edge-density gate.** The symmetric graphon W=F₀+F₀ᵀ is binary, and F₀ is transitive (outdegrees are nondecreasing in rank). Therefore b(F₀)=t(W)/6, where t is triangle density, and its mass is d/2 with d the edge density. Put d₃=2/3, d₄=3/4. We have dist(d,{d₃,d₄})≤72s. Outside the interval [d₃,d₄], Goodman's inequality t≥2d²−d already gives s≥(d−d₃)(d−d₄)/3≥dist/36. Inside that interval the triangle-density extremizer has three equal parts (1−v)/3 and a fourth part v∈[0,1/4]. Substituting in (t−(11/6)d+1)/6 gives v(1−4v)²/54. Now d−d₃≤2v/3 and d₄−d=(1−4v)²/12, and the larger of the two distances is at least 1/24. These facts give s≥dist/72.

The exact Goodman identity is t=2d²−d+2 Var(deg W)+P, with P=∫W(x,y)(1−W(x,z))(1−W(y,z)). This follows by expanding the integrand. Thus
```
P + 2 Var(deg W) ≤ 6s−2(d−d₃)(d−d₄) ≤ 18s.
```
In the last step use |product|≤dist/12 inside the interval; outside it the product is nonnegative.

**An elementary cluster edit.** In U=1−W, choose k random anchor tags, putting each tag into the cluster of its first U-neighbor on that list, with unmatched tags as singleton dust. A false same-cluster pair is charged to a probe adjacent to both ends of a U-nonedge and contributes at most kP. A U-edge with ends assigned differently is charged to a probe adjacent to only one endpoint, worth at most 2kP, unless both endpoints are unmatched. The latter mass is bounded by ∫deg(U)(x)(1−deg(U)(x))^k≤1/(k+1). These bounds follow by union and Fubini, with no independent-pair assumption on vertices in a realized cluster partition. Taking k=ceil(s^(-1/2)) gives some complete multipartite V with distance Δ≤109√s from W when 0<s≤1.

Pick the nearest K∈{3,4}. The size-biased average absolute error ξ of V's part mass from 1/K is bounded by Δ+3√s+72s≤184√s, using the degree estimate; dust has part mass zero. Parts smaller than 1/(2K) have total mass at most 2Kξ, while the sum of absolute mass errors of the other parts is at most 2Kξ. Hence the number of large parts differs from K by at most 4K²ξ. For s≤10⁻¹⁶ this is less than one. Moving dust, small classes and excess masses to deficient parts rebalances to exactly K equal parts, changing at most 4Kξ of vertex mass. The resulting complete multipartite W_* has distance D≤Δ+8Kξ≤6000√s from W.

**A directive orientation gate.** Orient W_* to agree with F₀ where possible, filling arbitrary directions on new pairs; call it B. Its distance from F₀ is D/2. The density of ordered B-paths with endpoints in one part is at most 3D/2, since transitivity in F₀ would require an arc between those endpoints. For each block-pair matrix, normalize each block to probability one and let p,q be the row and column means. Relative to its row and column majority bits the error rates are ≤2∫p(1−p) and ≤2∫q(1−q). Their sum bounds the disagreement of the two majority bits on a random pair. Since these bits depend separately on row and column, the smaller mass of either row-majority value is at most that disagreement. Thus making the block-pair orientation constant costs at most 4(∫p(1−p)+∫q(1−q)) in the normalized matrix. Sum over pairs, accounting for both direction entries: the global edit is at most 8K times the aforementioned two-path density, or ≤48D. The resulting constant-part tournament has no directed three-cycle, since a cyclic class triple has ordered density at least 1/K³, whereas F₀ is acyclic and the possible new cyclic density is bounded by 3·49D<1/64 for s≤10⁻¹⁶. Hence it is an ordered K-part model C₀ at distance at most 49D from F₀.

**Recover the original rows.** Sort the degree values of C₀ to the balanced rank staircase f_*(x)=floor(Kx)/K. The degree distribution of F₀ differs in monotone-transport L¹ by at most its kernel distance 49D from C₀: matching degrees on the same tags gives one coupling, and the monotone quantile coupling is optimal on a line (by uncrossing). Adding the removed mass gives ‖f−f_*‖₁=ε₀≤294003√s, on ranks. Let F_* be this ordered rank model. The original compression cost difference in weights f was at most s, so changing the weights to f_* adds at most ε₀; replacing F by F_* adds at most another ε₀. In a row of F_* with outgoing degree j/K, subtract the price (j−1/2)/K from the column weights f_*; this introduces at most another ε₀ in total by the row-budget difference. Every entry disagreeing with F_* then pays at least 1/(2K) times its absolute change. Thus
```
‖A−F_*‖₁ ≤ 2K(s+3ε₀) < 10⁸√s.
```
For s≥10⁻¹⁶ the claimed bound is trivial. For s=0 apply the small-s argument with an arbitrarily small positive upper bound on defect; equivalently use the [exact equality theorem](https://github.com/eliottcassidy2000/math/commit/eab04023028814a0685fb775024771af67db9217). All operations can be implemented using finite anchor lists and near-minimizing finite measurable partitions; the final model can be taken rank-canonical with K the nearest edge-density regime, so measurability of the per-seed final choice needs no measurable selection of arbitrary graphon equivalences.

## B. Quantify the contradiction in the actual nested limit

Assume all finite actual nested diagrams admit uniform retention at least e−δ, e=28/43. Apply the same compactness and joint Ramsey subsequence-invariant reduction as in the cited nested proof; no exact equality is required to preserve these linear coverage inequalities. In each ordinary cone q≤1−e+δ and b≤2q−e+δ, so the mean defect is ≤43δ/18. The lower supporting bound on link survival also gives q≥1−e−18δ/25. By Jensen, each ordinary kernel can be coupled to a canonical ordered kernel at mean L¹ cost at most ε=10⁸√(43δ/18). The coupling shares the tags and pair uniforms; for each individual spoke the disagreement probability is at most ε. The resulting regime weight differs from 27/43 by at most w=24(δ+ε), since the two ideal omission means differ by 1/24.

For an outer shared fan link, its allowed bit is the OR of two actual spoke omissions. Coupling both to canonical bits changes this permission with probability at most 2ε. The actual link differs from its own permission by at most δ+2ε+w: it is retained only if permitted, its marginal is at least e−δ, and its permission probability is at most e+2ε+w. Thus coupled outer link bits differ from their ideal permission bits with probability at most δ+4ε+w, individually. These errors need not be independent: the expected absolute error of their empirical mean still obeys the same bound. The tent h(a)=min(a,1/3,1−a)/3 has Lipschitz constant 1/3 and range [0,1/9]. The ideal empirical outer test has expectation at most 5/86+w/9 by conditional Jensen. Thus the actual outer expectation adds at most (δ+4ε+w)/3 to that.

In the inner cone the ordinary outgoing probability has average L¹ error at most ε. Even with arbitrarily dependent special label, its mixed-link constraint gives Eg≥2(e−δ)−1 and the mean special omission is ≤1−e+δ. The proof of the tent inequality therefore gives E h(α)≥6/86−(8/3)δ−ε. The empirical finite fan test loses at most 1/(6√R). The outer and inner bits on these R edges are the same actual edges. Let R→∞ and combine:
```
1/86 ≤ (8/3)δ+ε +(δ+4ε+w)/3+w/9
     ≤ (41/3)δ+13ε.
```
For δ=10⁻²³, ε<1/2000 and the right side is less than 1/86 by rational arithmetic. This contradiction excludes the threshold on some finite actual nested diagram, and consequently on the full host. The finite diagram extraction through compactness remains nonconstructive.

## Replay of the constant gates

```js
const ok=x=>{if(!x)throw Error("failed")};
// 1e8 sqrt((43/18)1e-23) < 1/2000.
ok(43n*2000n**2n<18n*10n**7n);
// 41/3 * 1e-23 + 13/2000 < 1/86.
const Z=10n**23n;
ok(86n*(41n*2000n+39n*Z)<6000n*Z);
ok(4*4*184*1e-8<1/4);
ok(147*6000*1e-8<1/64);
ok(8*(1+3*(294000+3))<1e8);
console.log("exact gap 10^-23; clustering and orientation gates checked");
```
