# A restriction-compatible Frobenius-fixed Gumbel tower of carousel completions

**Proved.** There is an explicit nested deterministic anchor at each bit length k_d=2^d−1, d=1,2,4,8,… . Restriction to the preceding equally spaced carousel preserves the entire tournament. In the periodic sign chart the anchors are fixed by x↦x². Their distances to uniform unmarked completions have the random-pair Gumbel limit, despite exact compatibility. Cubing is a sharp countertest: it changes asymptotically half the periodic labels, and an elliptic fixed-point count gives the exact number.

This extends [Hadamard’s prime-address anchors](https://github.com/eliottcassidy2000/math/commit/d80e0d3d433825d29d5968b66103c5abdf259d7c) to a composite tower with restrictions, rather than merely another fixed-length low-correlation construction. The odd parity gauge also turns the [alternating root](https://github.com/eliottcassidy2000/math/commit/6aafd8d470112d2dc13d9048aa53797ff9f9d0a3) into the constant periodic root. It does not turn Euler’s fixed macroscopic templates into independent reads.

## 1. Build the tower and separate the notions of symmetry

In a fixed algebraic closure of F₂ let G_d=F_(2^d)^×. Start with b₁(1)=+1. At d≥2, let H=G_(d/2); on H retain b_(d/2), and at all other x set b_d(x)=χ_d(x)=(-1)^Tr(x), where the trace is absolute. Every b_d is invariant under squaring since the subfield is stable and trace is squaring-invariant. The raw trace character alone is *not* compatible: it is constant +1 on H, since the relative extension is quadratic.

Use compatible cyclic generators (g_(d/2)=g_d^L, L=2^(d/2)+1). These can be chosen successively: units modulo k_d surject onto units modulo its divisor k_(d/2). On the standard 2k_d circle, arrows for cyclic differences 1,…,k_d−1 point forward; antipodal pair j,k_d+j is oriented by a_j=(-1)^j b_d(g_d^j) for 0≤j<k_d. Equally spaced inclusion multiplies vertex indices by L and respects the non-antipodal arrows. Since L is odd, the antipodal signs restrict exactly. The direct limit therefore exists as a tournament. Squaring acts on the *gauged slot labels*, not as a claimed automorphism of the circular tournament; a marking is needed. The arithmetic clock at d=32 has k=2^32−1=3·5·17·257·65537, exactly the five Fermat axes together.

## 2. Exact seam and the Gumbel scale

Let B_d count negative labels. Because χ_d is +1 on H, B₁=0 and B_d=2^(d−1)+B_(d/2) for d≥2. The patch changes m_d=B_(d/2) entries. For t≠1 the raw multiplicative autocorrelation is exactly −1 by summing χ_d((1+t)x) over x≠0. Replacing m_d entries changes an autocorrelation by at most 4m_d, hence
```
|C_d(t)+1| ≤ 4m_d,     C_d(t)=Σ_(x∈G_d) b_d(x)b_d(tx).
```
The defect does not disappear uniformly at a smaller order. For t∈H other than 1 there is an exact seam:
```
C_d(t)=−1−|H|+C_(d/2)(t).
```
Indeed H and its complement are stable, and the raw trace product is +1 on H. Thus the largest off-shift covariance in absolute value is Θ(k_d^−1/2). At d=32, exactly 32,906 slots are changed from the raw trace, so |C_d(t)|≤131,625, or normalized at most 0.00003065.

For odd k the antiperiodic extension of a_j equals (-1)^j b(g^j) for every integer j. Its signed shift autocorrelations are (-1)^r C(g^r). For independent fair target signs ξ_j, the normalized deficit (k−2D)/√k from the anchor class is the maximum absolute value of the k linear forms k^−1/2 Σ_j a_(j+r) ξ_j. Here D is the quotient Hamming distance of [the near-regular completion cube](https://github.com/eliottcassidy2000/math/commit/40fcdccd0addfec2f5dfacec2f4a395e30921347). Distinct shifts have covariance O(k^−1/2). The bounded-entry [high-dimensional rectangle CLT](https://arxiv.org/abs/1412.3661) compares these forms to a centered Gaussian vector of the same covariance with o(1) rectangle error (log^7(2k)/k tends to zero). The [Gaussian maximum comparison](https://arxiv.org/abs/1301.4807), applied to both signs of every coordinate, compares the Gaussian maximum to independent standard normals in absolute value with uniform error O(k^−1/6 log^(2/3) k). The extreme-value limit is therefore
```
Pr( b_k [ (k−2D)/√k − b_k ] ≤ z ) → exp(−exp(−z)),
b_k=√(2 log(2k)) − (log log(2k)+log(4π))/(2√(2 log(2k))).
```
A uniform target word induces a uniform target class up to exponentially small total variation. After the parity gauge, classes are periodic rotation orbits with global negation. For odd k a shift cannot negate a word (its order is odd); exceptional orbit sizes require period ≤k/3, and there are at most k2^(k/3) such words. Both word and uniform-class sampling thus have exponentially small exceptional mass. No independence of the coordinates as Rademacher variables was assumed.

## 3. A failed third return counted by an elliptic curve

Write M_d for the number of x∈G_d where b_d(x³)≠b_d(x). At d≥4 one has gcd(3,L)=1, so x³ lies in H exactly when x does. Both raw labels are + on H. Therefore M_d=M_(d/2)+M_d^raw, where
```
M_d^raw=(2^d−Σ_(x∈F_(2^d)) (−1)^Tr(x³+x))/2.
```
The sum is #E(F_(2^d))−(2^d+1) for E:y²+y=x³+x, by the Artin–Schreier trace test, including the point at infinity. Since #E(F₂)=5, its Frobenius eigenvalues are −1±i. The [Frobenius point-count formula](https://www.numdam.org/item/JTNB_1995__7_1_219_0.pdf) gives M_d^raw=2^(d−1)+Re((-1+i)^d). In this tower M₂=2, M₄=6 and, for d≥8, M_d=2^(d−1)+2^(d/2)+M_(d/2). In particular M₃₂=2,147,582,358. Cubing is a clock endomorphism, not a permutation at these sizes. The formula is a label-disagreement count, not a claim about physical edit distance under [3].

Exact finite check using primitive binary polynomials 0x7, 0x13, 0x11d, 0x1100b: at d=2,4,8,16 the patch sizes are 0,2,10,138; square invariance and cube mismatches (2,6,150,33174) were checked on every slot. The autocorrelation bound was checked at every nontrivial shift through d=8 and at 509 distinct shifts at d=16, including every nontrivial shift in the old subfield. The d=32 numbers are analytic evaluations, not brute-force outputs.

**Scope.** This is a finite cyclotomic Frobenius/forgetful-chart test, not a construction of an absolute shtuka. Exact gluing under restriction and one power return coexist with small covariance but do not provide invariance under another power return. A next test is to classify which additional power returns a restriction-compatible weakly correlated binary bank can support, allowing a prescribed color action rather than demanding pointwise labels.
