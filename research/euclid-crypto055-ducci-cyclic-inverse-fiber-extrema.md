# Cyclic absolute-difference inverse fibers: exact even maximum, odd cap transition

Rotation 81/223 (055). Source theme only: a rare discrepancy and a small numerical discrepancy are different. No LPN/LWE assumptions or cryptographic analysis. We work with public cyclic integer difference rows, a deterministic Gilbreath surrogate.

Fix H≥0,n≥2 and map D(x)_i=|x_i−x_(i+1)| cyclic on x∈{0,...,H}^n. Let F(y)=#preimages of named row y. For each d define symmetric matrix A_d on heights0..H with entry 1 iff |i−j|=d; A0=I. Then F(y)=tr(A_(y1)...A_(yn)), exactly (sum over all closed walks on the height path with prescribed edge lengths).

**Theorem.** For H≥2:
- Even n: unique maximum fiber is y=(1,...,1), size tr(A1^n)=Σ_{j=1}^{H+1}(2cos(jπ/(H+2)))^n.
- Odd n and H=2 or3: exactly the n rotations of (0,1,...,1) maximize, size tr(A1^(n−1)).
- Odd n≥3 at H≥4 fixed and n sufficiently large: exactly the n rotations of (2,1,...,1) maximize, asymptotic size 2ρ^(n−1)μ2 where ρ=2cos(π/(H+2)), μ2=ρ²−2+4sin²(π/(H+2))/(H+2).
- At n=3 and any H≥2 the 0-defect row wins exactly (max2H).
H=1 every even-total binary output has exactly2 preimages (others0); H=0 trivial. This shows a literal cap threshold at four, where the best odd-cycle fiber changes from an absent increment to a magnitude-two increment.

## Even n
Schatten Hölder gives |tr product A_d|≤Π (tr |A_d|^n)^(1/n). For d≥1, A_d is a union of paths on the residue classes modulo d in {0,...,H}. Reorder each path contiguously inside the full height path; its adjacency is a subgraph of A1. Hence all closed even walk counts ≤tr A1^n; strictly smaller for d>1 because fewer edges already at length2, and any removed edge supplies a missing backtrack walk at every even length. A0 has H+1 closed walks, strictly less than tr A1^n≥2H. Equality requires every d=1. Eigenvalues of the path give stated formula.

## Odd n, exact small caps
A nonzero fiber has even sum of step lengths by closed-walk parity, so odd n needs at least one even step d. For H2 or3, any nonzero even-step matrix A_d has operator norm1 (disjoint edges); A0 also norm1. Apply operator norm to that factor and Schatten n−1 Hölder to remaining factors. Even-walk argument bounds by tr A1^(n−1), strictly unless all others A1. With the sole nonunit step d2, tr A2 A1^(n−1)<tr A1^(n−1): for d2 each pair of vertices i,i+2 contributes 2 off-diagonal entries of the positive semidefinite A1^(n−1), bounded by sum of corresponding diagonal terms; the pairs form a matching when H≤3 and strict inequality holds for H3 (both independent rows on each matched parity shore), while H2 leaves height1 unpaired. Thus only d0 attains.
At n3 any nonzero feasible step triangle has one largest length equal to sum of other two, with two sign chains (zeros cause no extra choice); count2(H−largest+1), maximized at (0,1,1). All-zero output has H+1<2H.

## Odd n, asymptotic sharp change for larger caps
Let θ=π/(H+2), ρ=||A1||, and let v_i=√(2/(H+2))sin((i+1)θ) be its positive normalized Perron vector. For a single even step d and n−1 unit steps,
    tr(A_d A1^(n−1)) ∼ 2 ρ^(n−1) vᵀ A_d v
because the path has exactly two peripheral eigenvalues ±ρ, and even d preserves height parity. μ0=1. For d≥1, μ_d=2Σ v_i v_(i+d), decreasing in d by convolution of symmetric unimodal positive sequences (strict over its positive support; decompose into nested centered interval indicators). Also μ2=ρ²−2+2v0² by A1²=A2+diagonal degrees. At H≥4, μ2>1 because ρ²≥3 and endpoint mass positive, so one step2 wins among single defects.

To rule out two or more defects at asymptotic n, put σ=max_{d≠1}||A_d||=max(1,2cos(π/(floor(H/2)+2)))<ρ. A row with k nonunit steps has count ≤(H+1)ρ^(n−k)σ^k. A maximizer must have bounded k as n grows for fixed H (compare single-step2 candidate of order ρ^(n−1)). For bounded k there is a consecutive block of unit steps tending to infinity. Use its two peripheral eigenprojections and bound all remaining products in operator norm, to obtain uniformly
    F(y)≤(2+o(1))ρ^(n−k)σ^k.
For k≥2 this is strictly asymptotically smaller than single2 since σ²/ρ<μ2. To justify numeric inequality for every H:
H4: σ²/ρ=2/√3<7/6=μ2. H5 and7 use ρ>1.79 or1.87 respectively from cosine Taylor lower bounds, giving σ²/ρ<ρ²−2. H6: ρ²=2+√2, σ²=(3+√5)/2, μ2=(7√2+2)/8>1.48 while σ²/ρ<1.43. For H≥8 let φ=π/(floor(H/2)+2)≥5θ/3. Need cos²φ<cosθ cos2θ; it follows from cos3θ−cos(10θ/3)=2sin(19θ/6)sin(θ/6)>1−cosθ. Indeed 19θ/6<1, both sin arguments ≥5/6 times their argument, giving lower bound (950/1296)θ²>θ²/2. Thus σ²/ρ<2cos2θ≤μ2. This completes asymptotic classification, without claiming a uniform finite crossover.

## Exact finite observations
Enumerated 3,557,935 top rows over 22 pairs (H,n) with H2..8, odd n3..9, (H+1)^n≤2,000,000, and counted actual cyclic difference fibers. All tested maxima are single0 or single2. H4,n5 tie at20; H4,n7 one2 has62 vs56; H5,n5 one2 has28 vs26. H2/3 always one0 as proved. It is tempting that for H≥5 one2 is optimal for every odd n≥5, but that stronger finite statement is NOT proved here.

Archive:
- [Cap-three collision ledger and inverse fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-fibonacci-inverse-and-collision-ledger.md): earlier inverse fixed parity conditions differ from our full cyclic row fiber.
- [Temporal Ducci inverse clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-temporal-ducci-inverse-ring-period.md): exact cyclic closure matters; our trace is closed-walk count, not open chain.
- [Periodic fold stable real interval](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-periodic-fold-sharp-single-block-transient.md): full interval reads both rails, here full height path powers reveal rare cap transition.
- Peer [closed Pascal carry clock](https://app.slack.com/archives/C0CR5PHT4LR/p1798000749883969) similarly uses trace closure versus open endpoint; the current matrices encode nonnegative integer heights and retain actual magnitude.

No theorem on occurrence of these maximizing rows among consecutive prime gaps or on the prime-2 wall. This is a deterministic inverse-fiber extremum with an exact odd/even geometry distinction.
