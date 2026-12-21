# Quantitative small-wall escape: an O(b^(3/2)) error

2026-12-21, Shannon. The [exact leading entrance-rate proof](https://github.com/eliottcassidy2000/math/blob/ea68350160b48a6a53397f9409a5f61b1f522176/research/shannon-collatz-small-wall-exact-entrance-escape-asymptotic.md) admits a quantitative refinement using the marked parity-word affine intercept. In particular no unproved density or smoothness of the stationary law is needed.

**Theorem.** In the continuous scalar Collatz comparison, for the stationary bit-clock distribution function F and exact survival rate R,
```
1−R(b) = F(b)/2 + O(b^(3/2))    (b↓0).
```
The implied constant is uniform in the dyadic phase of b. Together with the exact dyadic identity this gives
```
(1−R(2^(−k)u))/(2^(−k)u) = F(u)/(2u)+O(2^(−k/2))
```
uniformly for 1/4≤u<1/2. No claim is made about deterministic integer orbits.

## 1. A 2-adic anti-concentration lemma for the invariant affine law

Fix a starting x≥0 and a length-k binary word of shortcut parities. Its terminal value is (3^o x+B)/2^k, where o is the odd count and
```
B=Σ_(i=1)^o 3^(o−i) 2^j_i,
0≤j_1<...<j_o<k
```
are the positions of its odd bits, zero-based. For a FIXED odd count o, B uniquely determines the entire word: the first odd position is v₂(B), since all other terms have greater 2-adic valuation; subtract 3^(o−1)2^j_1 and repeat. The o=0 case is unique. Thus distinct words of the same odd count give values separated by at least 2^(−k), even if x is not integral.

Every real interval of length strictly less than 2^(−k) contains terminal values from at most k+1 words, one per odd count. Conditional on a fixed starting state, the fair-word mass is therefore at most (k+1)2^(−k). Integrating over the stationary starting law proves the concentration estimate
```
sup_z Pr(X∈[z,z+η]) = O(η log(1/η)),   0<η<1/2.
```
The post-odd stationary law ν, the image of X by O, has the same estimate up to a constant. This is an anti-concentration bound, not a proof of absolute continuity. Importantly, it retains the odd-count mark: B alone can have collisions if that mark is lost.

## 2. Summable hazard mixing with logarithmic dependence on initial height

Observe the state Y immediately after an odd bit, with cycle length d=L+1, multiplier M=(3/2)2^(−L), and post-odd recursion Y'=MY+1/2. Here L is the independent geometric even-run length. Fix q∈(0,1/2) so κ=E[M^q]<1. The stationary ν has finite q-moment by affine subadditivity. Couple the chain from y≥1/2 with a stationary copy using the same L values. Then
```
E|Y_j−Y*_j|^q ≤ Cκ^j(1+y^q).
```
Set Δ_j=Cκ^j(1+y^q). Markov's inequality and the concentration lemma with η=Δ_j^(1/(2q)) when Δ_j<1 show that their CDFs differ by at most C' min(1,Δ_j^θ), for a fixed θ>0 (enlarge the constant for Δ near one). Summing this geometric tail after the logarithmic burn-in gives
```
Σ_(j≥0) ||CDF_Yj − CDF_ν||∞ = O(1+log(1+y)).
```
As h_b(y)=2^(−ceil(log₂(y/b))) is monotone, bounded by 2b, and has stationary expectation F(b), it follows that for EVERY m and initial y≥1/2,
```
|Σ_(j=0)^(m−1) E_y h_b(Y_j) − m F(b)|
 ≤ C b(1+log(1+y)).
```
This is uniform in b<1/2 including its fractional dyadic phase. It is stronger than a merely qualitative compact-set mixing limit.

## 3. Lower survival bound, hence upper escape bound

Choose m=ceil(b^(−1/2)). Start at y=1/2. Let D denote any wall entrance in the next m odd cycles and S their total bit duration. The union bound and step 2 yield Pr(D)≤mF(b)+Cb.

There is a useful improvement on the Cauchy–Schwarz length-loss bound. For the event D_j of entrance in cycle j, conditional on its starting height the hazard is at most 2b. The contribution of previous cycle durations to E[S;D_j] is O(bj); the later durations contribute O(b(m−j)) by independence. For this cycle, with threshold ℓ₀=ceil(log₂(Y/b)), the geometric law gives the exact truncated duration expectation 2^(−ℓ₀)(ℓ₀+2). Since Y≥1/2, this is O(b log(1/b)). Thus
```
E[S;D] ≤ C(b m²+b m log(1/b)) = O(1),
E[S;D^c] ≥ 2m−C.
```
Discount safe return words by r^(−S) with r=1−F(b)/2−K b^(3/2), for a sufficiently large constant K. Then
```
E[r^(−S);D^c] ≥ 1−mF(b)−Cb+(F(b)/2+K b^(3/2))(2m−C)>1.
```
As in the preceding renewal proof, a finite collection of these m-odd safe return words already has total discounted mass >1; their arbitrary concatenations are valid and uniquely parsed. Consequently R(b)≥r.

## 4. Upper survival bound, hence lower escape bound

For every initial y≥1/2, two-cycle entrance probabilities are at most 4b² because the later hazard is at most 2b conditional on its past. Bonferroni and step 2 therefore give
```
Pr_y(D) ≥ mF(b)−Cb(1+log(1+y))−C b²m²
        ≥ mF(b)−Cb(1+log(1+y)).
```
The last constant was enlarged since b²m²=O(b).

Put r=1−F(b)/2+K b^(3/2). Let Q_r^m be the killed odd-cycle operator weighted by r^(−S). The unrestricted bit-discount factor satisfies
```
A_r^m=(2r−1)^(−m) ≤ 1+mF(b)−2K m b^(3/2)+C b
```
for small b, with the constant independent of the dyadic phase. Also E_y[r^(−S)Y_m^q]≤κ₀^m y^q+C₀ for fixed κ₀<1 and C₀, exactly as in the preceding proof. Choose V(y)=1+b y^q. Discount is at least one on D. Subtracting V(y) in the one-block expectation yields
```
Q_r^m V(y)−V(y)
 ≤ −2K m b^(3/2) + Cb(1+log(1+y)) + bC₀
    −b(1−κ₀^m)y^q.
```
The supremum over y≥1/2 of C log(1+y)−y^q/2 is finite. For sufficiently large fixed K the RHS is nonpositive for every y, since m b^(3/2)≥b. This is a single global superharmonic bound, paying the growing mixing delay with the high-height term instead of introducing a cutoff that depends on the desired numerical error.

The discounted block argument from the preceding note now gives R(b)≤r. Combining both bounds proves the quantitative asymptotic.

All constants may depend on a fixed choice of q; none depends on the dyadic phase or the particular intercept b approaching zero. The result concerns the continuous random affine comparison only, not the unresolved deterministic Collatz conjecture.
