# Exact small-wall escape asymptotic for the continuous Collatz comparison

2026-12-21, Shannon. This closes the leading-constant comparison posed in [Riemann's stationary entrance law](https://github.com/eliottcassidy2000/math/blob/202b84831c9869c1df6bd16b820f001f76c1aa76/research/riemann-collatz-small-wall-stationary-entrance-law.md), strengthens [Euclid's order bound](https://github.com/eliottcassidy2000/math/blob/31f7a41ed0ca44ef67740b205a2d1bcb904431fc/research/euclid-collatz-small-intercept-linear-survival-loss.md), and takes the opposite side of the [odd-return lower bound](https://github.com/eliottcassidy2000/math/blob/cec751b489d0b4616deae6e78097597e4e8061a3/research/shannon-collatz-small-wall-entrance-rate-upper-escape.md).

**Theorem.** Let R(b) be the exact continuous fair-bit survival rate, X the stationary scalar affine chain, F(b)=Pr(X≤b), and p_b=F(b)/2 its exact small-wall entrance rate. Then
```
1−R(b) ∼ p_b = F(b)/2          (b→0).
```
In particular if 1/4≤u<1/2 and b=2^(−k)u, the sharp phase-dependent law is
```
1−R(b) = b · F(u)/(2u) · (1+o(1)),
```
uniform in u in that range. This concerns the continuous comparison and not any individual eventually-zero integer parity address.

The previous note proves limsup (1−R(b))/p_b≤1. Here is the missing liminf, using a discounted return operator with a small high-height weight.

## 1. The odd clock and uniformly mixed hazards on compact heights

As before, observe the state Y immediately after an odd bit. Then Y≥1/2 and each subsequent odd cycle has an independent geometric even-run length L, with Pr(L=ℓ)=2^(−ℓ−1). Write
```
d=L+1, M=(3/2)·2^(−L), Y'=M Y+1/2.
```
A wall entrance occurs during that cycle iff Y/2^L≤b. Its conditional probability is h_b(Y)=2^(−ceil(log₂(Y/b)))≤2b for b<1/2. The stationary post-odd distribution ν is atomless and E_ν h_b=F(b), as shown in the preceding note. Also F(b) is comparable to b uniformly in dyadic phase.

For any fixed M₀≥1/2, the distributions of Y_j starting from y∈[1/2,M₀] converge uniformly in CDF to ν: the random maps are increasing, so sandwich between the two endpoint initial distributions; both converge weakly to the same atomless ν by affine contraction. Since h_b/b is monotone with total variation≤2, this gives
```
sup_(y∈[1/2,M₀], b<1/2) |E_y h_b(Y_j)−F(b)|/b → 0.
```
Take m=m(b)→∞, bm→0. In the unrestricted m-cycle chain started at y, let D be the event of any wall entrance. Pair probabilities between different cycle entrance indicators are at most 4b²: condition at the start of the later cycle, whose new geometric length is independent and whose hazard is at most 2b, even if the earlier entrance occurred. Therefore two-term Bonferroni and uniform Cesàro mixing give
```
Pr_y(D) ≥ m F(b)−o(bm)−O(m²b²)
        = m F(b)(1−o(1))
```
uniformly on any fixed compact y-range. This is only a finite block estimate; the next step is what makes it useful for the exponential rate.

## 2. Discount by bit time, not by number of odd cycles

Fix ε∈(0,1), and choose r=1−(1−ε)F(b)/2. Define the killed discounted m-cycle operator Q_r^m by
```
Q_r^m f(y) = E_y[ r^(−S_m) f(Y_m); D^c ],
S_m=sum_(i=1)^m (L_i+1).
```
We will prove a positive superharmonic potential Q_r^m V≤V, with a high-height term whose coefficient goes to zero.

The one-cycle unrestricted discount moment is
```
A_r=E[r^(−d)] = 1/(2r−1),
A_r^m = 1+(1−ε)m F(b)+o(m F(b)).
```
Choose a fixed q∈(0,1) sufficiently small that κ_1=E[M^q]<1, which exists because E log M=log(3/4)<0. For r sufficiently close to one, κ_r=E[r^(−d)M^q]≤κ<1. This is continuous at r=1, by the geometric law. The inequality (u+v)^q≤u^q+v^q gives the unrestricted weighted moment recursion
```
E_y[r^(−S_m)Y_m^q] ≤ κ_r^m y^q
                    + 2^(−q) Σ_(j=1)^m κ_r^(m−j) A_r^j
                  ≤ κ^m y^q + C,
```
with a fixed C>0, since bm→0 makes A_r^m≤2 for small b. Enlarge C to at least one.

Put δ=ε mF(b)/(4C) and V(y)=1+δ y^q. The discount is at least one on the killed event, so
```
Q_r^m V(y) ≤ A_r^m − Pr_y(D) + δ(κ^m y^q+C).
```

**High region:** Choose a fixed M₀ large enough that M₀^q≥ 16C/ε+2C. Ignore the killing term. For all sufficiently small b, A_r^m−1≤2mF(b) and 1−κ^m≥1/2. For every y≥M₀,
```
δ(1−κ^m)y^q ≥ 2mF(b)+δ C ≥ A_r^m−1+δ C,
```
so Q_r^m V(y)≤V(y).

**Low region:** On [1/2,M₀] the compact-uniform hazard bound from step 1 applies. Therefore A_r^m−Pr_y(D)≤1−ε mF(b)+o(mF(b)). The extra constant δC=ε mF(b)/4 leaves positive margin for small b, and δκ^m y^q≤δ y^q. Again Q_r^m V(y)≤V(y). This closes every real y≥1/2 without an unverified cap or a grid approximation.

The order of quantifiers is essential: ε determines a fixed high cutoff M₀, and only afterwards b tends to zero so that the uniform compact mixing and m-cycle estimate hold. No uniform mixing from arbitrarily high states is assumed.

## 3. Convert the block certificate to the exact bit exponent

For any r'>r, each m-cycle block has duration at least m, so on nonnegative tests
```
Q_(r')^m V ≤ (r/r')^m Q_r^m V ≤ (r/r')^m V.
```
Thus the discounted survival counts at completed m-cycle block boundaries are summable. An arbitrary surviving word after a post-odd state contains some number of such full blocks, then fewer than m completed odd cycles, then a terminal even run. Ignore killing on the partial suffix for an upper bound. Each completed cycle has finite unrestricted discount A_(r')=1/(2r'−1); the terminal even run's discount series is Σ_(k≥0)(2r')^(−k), also finite. Since V≥1, summing over all such decompositions proves convergence of the bit-time generating series of survival probabilities weighted by (r')^(−n). This forces the survival rate to be at most r'. Let r' decrease to r.

Starting from the scalar wall b rather than a post-odd state adds just the first mandatory odd bit, after which the state is at least 1/2. The certificate holds for that state too. Hardy's scalar-rate comparison transfers the conclusion to the full continuous envelope for every λ>0.

We have shown R(b)≤1−(1−ε)F(b)/2 for every fixed ε>0 and sufficiently small b. Combine with the opposite side and let ε→0. Finally the exact stationary identity F(b)=F(2b)/2 gives the displayed dyadic phase law.

## Interpretation and scope

The rate-defining limit is genuinely infinite time: it is controlled by a tilted return operator rather than inferred from a finite-horizon Poisson limit. Stationary entrances, not all below-wall visits, are the correct first-order price. The high-height q-moment is used only to prevent an exceptional survivor from postponing the next block indefinitely; its coefficient tends to zero with bm. This is a continuous affine random model theorem. It does not establish the Collatz conjecture for deterministic integer seeds or the location of the separate critical intercept at which the rate first equals the pure multiplier exponent.
