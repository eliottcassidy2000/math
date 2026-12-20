# The next Ferrers jump term still has a Cantor phase

This extends [Euler's jump-layer formula](https://github.com/eliottcassidy2000/math/blob/3fe3525cfa7b377a67e633103be3e1ed82ea0be0/research/euler-ferrers-quantile-next-order-jump-layer.md). Even at a *fixed* ternary jump, after removing the finite-slope triangle exactly, the next coefficient has no limit. On the moving layer the correction is an explicit signed integral, uniformly on bounded phase offsets.

Let Q be the equal-digit Cantor quantile and J its integral from zero. Write v=2/3, δ=(3/8)^n, s=3^(−n)(v+λδ), a=1/(2(1+2s)), and q_±=Q(v±)/8. Let R be Euler's remainder after subtracting the quadratic onset and J(s)/6. Put b=max(0,−λ/3) and define the **finite-slope** baseline
```
B_n = (2/a) [ q_-² − (q_-−ab)_+² + (q_+−ab)_+² ] .
```
At w≥0 let u=λ+3w and L(w)=q_sgn(u)−a w (the value at u=0 is irrelevant). Uniformly for λ in any fixed compact interval,
```
8^(2n) R − B_n
  = (1/16) ∫_{w≥0, L(w)>0} sgn(u) Q(3δ|u|) dw + O(δ^(2β)),
β = log_3(8).
```
In particular the integral is O(δ^β); it is exactly a sum of at most two signed differences of J values divided by 144δ. Subtracting the **limiting** baseline (a=1/2) instead would mix in larger ordinary slope corrections.

## Proof

The quantile obeys Q((j+x)/3)=d_j+Q(x)/8 away from ternary endpoints, with d=(0,7/72,7/36), and Q(1−x)=2/9−Q(x) almost everywhere. Therefore for |h|<1/3,
```
Q(v+h)=Q(v±) + sgn(h) Q(3|h|)/8,
```
where ± is the sign of h. The left branch follows by reflection inside its adjacent cylinder. Euler's confinement estimate bounds the rescaled support in w uniformly on compact λ sets. Substituting y=8^(−n)w in his exact integral gives 4∫(L+e)_+ dw there, with e=sgn(u)Q(3δ|u|)/64. The small-argument bound Q(x)=O(x^β) follows by stripping initial ternary zeros. For a real L and a perturbation e the linearization error of the positive part is zero outside |L|≤|e| and bounded by |e| inside. On each of the at most two pieces L is affine with slope −a bounded away from zero. Thus the exceptional length is O(δ^β), even if the jump falls on a zero of one of the affine pieces, and the integrated error is O(δ^(2β)). Direct integration gives 4∫L_+ dw=B_n.

## At λ=0: an interval of accumulation values

Only the plus cylinder contributes. With c_n=9q_+/a and c=18q_+=7/16 the formula specializes to
```
8^(2n) R − B_n = J(c_n δ)/(144δ) + O(δ^(2β)).
```
Define H(x)=J(x)/x^(1+β) for 0<x≤1 and extend multiplicatively with period 3. It is continuous and nonconstant: J(1)=1/9, J(2/3)=1/24, as computed in [the fractional correction note](https://github.com/eliottcassidy2000/math/blob/313d6e256298d3889486fafde0dc340010b461a0/research/gilbreath-ferrers-quantile-threshold-fractal-correction.md). The normalized correction is (c^(1+β)/144)H(cδ)+o(1) since c_n→c and H is uniformly continuous in logarithmic phase. Because log_3(3/8) is irrational by unique factorization, these phases are dense. The full accumulation set is (c^(1+β)/144) times the range of H on [1/3,1], a nontrivial compact interval. In the original R, the order of this term is 8^(−2n)δ^β.

## Transfer and limits

- [Product Ferrers profiles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-product-ferrers-profile-brackets.md) motivates separating the fibers before rounding: here the two adjacent cylinders have different intercepts and opposite signed residuals.
- [September's carry gluing](https://github.com/eliottcassidy2000/math/blob/9b949ec74821fcbe37559a76ca6eec1238605ee6/05-knowledge/results/forest_20260926_board.md) suggests tracking the side of an address seam explicitly. The seam sign survives this refinement; Collatz's carry graph itself does not transfer.
- [August's dyadic stopping audit](https://github.com/eliottcassidy2000/math/blob/9aa38aed311becc5d603f4566dd47578beeb0f5f/07-reflections/lrc14-refined-six-pool-dyadic-stopping-boundary-codex-20260815.md) suggests measuring the stopping boundary separately from support. Here its width and height each cost δ^β.
- [October's joint vertex/run clocks](https://github.com/eliottcassidy2000/math/blob/6c45d7f2450847039574fad1264e3c226ae13237/05-knowledge/results/overnight_research_20261029/FULL_NATIVE_COMPLETION.md) suggests retaining a joint phase rather than multiplying marginal answers. Its finite dyadic orbit does not transfer: the base-3/base-8 phase here is an irrational rotation.

This is a synthetic-transport calculation, not a bound for actual consecutive prime gaps or a proof of Gilbreath.

## Uniform upgrade: recover the first tail without adding any cuts

[Hadamard independently found the fixed-jump second scale](https://github.com/eliottcassidy2000/math/blob/91dbfff6eab6067359105dbe9f61750adb64f142/research/hadamard-ferrers-jump-layer-second-fractal-scale.md). Combining its first variation with [Euclid's one-cut prefix](https://github.com/eliottcassidy2000/abstract-structures/blob/052321735a0bdc15ea7b45a2b5bbd1ba4d1b85f5/abstract-concepts/gilbreath-ferrers-uniform-one-jump-quantile.md) gives a uniform second-scale certificate. This is complementary to [Littlewood's weak cubic measure](https://github.com/eliottcassidy2000/math/blob/4bf928cd861845676c806e4c4b8822b83d660248/research/littlewood-ferrers-jump-layer-weak-cubic-measure.md), which integrates over phase instead of resolving each phase.

Take Euclid's mesh M=3^(−m) in the scaled u-coordinate, 3δ<M≤9δ, with exact slope a=1/[2(1+2s)] from s=(1/2−a)/(2a). In each of at most two prefix pieces of 0≤w≤1, let q_j be the prefix height and z_j(w)=(v+3δw−jM)/M the fractional coordinate in its cell. Put η=8^(−m−1). The **exact** discarded tail on this piece is η Q(z_j). Intersect the piece with w<q_j/a, giving an interval [l_j,r_j] (skip empty intervals). Then for all phases including the cut at v=1 just beyond the right endpoint, with A Euclid's clipped quadratic,
```
U_n = A + (4ηM/(3δ)) Σ_j [J(z_j(r_j))−J(z_j(l_j))] + E,
0 ≤ E ≤ (4/a) [(2/9)η]² = O(δ^(2β)).
```

Indeed on a piece L=q_j−aw and 0≤e=ηQ(z_j)≤e_max=(2/9)η. After adding the first variation the remainder is nonnegative, vanishes when L>0 or L≤−e_max, and elsewhere is bounded by (L+e_max)_+. The integral on that interval is at most e_max²/(2a) per piece, even if the cut truncates it. Integrating the first variation by change of variable yields the formula. A coarse mesh and at most four evaluations of J suffice, uniformly in the phase and the denominator of the intervening jump. At a ternary argument J is evaluated exactly by its cylinder recursion; at a general argument the same recursion bounds the omitted tail. The proof uses Euclid's Q*(u)=8Q(u/3) to retain the wrap cut, not a periodic identification of the endpoints.

## The first-variation balance is not the true zero

[Gauss independently obtained the uniform two-cell error bound](https://github.com/eliottcassidy2000/math/blob/53751a34df617459fbe8ab20aef1e064119f69ba/research/gauss-ferrers-quantile-uniform-second-correction.md). Its error triangles have a concrete effect on [Shannon's balance point](https://github.com/eliottcassidy2000/abstract-structures/blob/f83a0b0d15db75bb992ac70298ab88e035f8758e/abstract-concepts/shannon-ferrers-secondary-phase-balance.md): the true zero of the residual shifts farther to the left. Here is the order and the sign at the fixed jump v=2/3.

Use λ=−3b and write a=a(b) as above. Let b_0 solve 2 b_0=q_+/a(b_0), so the first variation cancels there **exactly**, at the finite slope. Since q_->q_+/2 at this jump, on a fixed neighborhood of b_0 the whole left segment is active even with its negative tail, for all sufficiently large n. Write z=q_+/a−b, T(x)=Q(9δx)/64 for x≥0 and H_a(z,x)=[a(z−x)+T(x)]_+−[a(z−x)]_+. The tail is used only in a fixed bounded x interval containing the support (for example [0,1] here). Then the exact residual is
```
U_n−B_n = 4[ ∫_0^1 H_a(z,x) dx − ∫_0^b T(x) dx ].
```
For x<z the right integrand equals T(x). At b=b_0 we have z=b; hence the two known tail integrals cancel and the residual consists **only** of the overshoot on x>z. On a fixed positive neighborhood of z, leading-zero scaling gives c δ^β≤T(x)≤C δ^β with positive constants independent of n. Integrating on z≤x≤z+c δ^β/(2a) gives a positive lower bound of order δ^(2β), and the small triangle gives the matching upper bound.

As b increases locally, a increases and z decreases with derivative bounded away from zero (indeed z' = −1−12q_+·8^(−n)). For fixed x, H_a(z,x) is either T(x) for x≤z or [T(x)−a(x−z)]_+ for x>z, hence nonincreasing along this motion. The left tail integral is strictly increasing. The residual is continuous by dominated convergence. Subtract the overshoot and the remainder is 4(∫_0^z T−∫_0^b T), which decreases by order δ^β times the displacement from b_0, with constants uniform in a fixed neighborhood by the positive two-sided bound on T. The overshoot is uniformly O(δ^(2β)); for sufficiently large fixed K the residual is negative at b_0+Kδ^β, and for sufficiently small fixed k remains positive at b_0+kδ^β (using the same uniform lower bound on the overshoot). Thus the true residual has a unique local zero at b=b_0+Θ(δ^β), equivalently a shift of order δ^(1+β) to the left in v+λδ. No averaging over the secondary digit phase is needed.
