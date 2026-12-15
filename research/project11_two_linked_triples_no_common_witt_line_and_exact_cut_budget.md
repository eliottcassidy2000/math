# Two independent linked triples still cannot share a Witt line

**PROVED, original coefficient ring.** [The two-cut quartet proof](https://github.com/eliottcassidy2000/math/commit/1383e7b19022a00119e51cd6aef2588a2973dfa6) fits two linked pairs to one line, with both pairs having independent seeds. Replacing both pairs by triples fails already modulo p²: **two distinct named triples cannot occupy one lifted line, even with completely independent corrections to their two seeds.** This answers the 3+3 question about the six-mark p=7 chart. The obstruction survives unramified extensions of relative degree prime to p, not an arbitrary longer clock.

## Original-clock equations for a line

Use the [uniform Witt packet](https://github.com/eliottcassidy2000/math/commit/ae544de3333050b5c5e0ac3615ac6dd737cc72dd), p≥5, with additive residue address t and nonzero multiplier a+t (a fixed choice of scale absorbs the slope λ used in the [six-mark example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/56a36d2797cd582f90c55d70043c8dcc05ecabf1/notes/project11-witt-longer-clock-teichmuller-phase-budget.md)). Let K=F_(p^p), with S f(y)=f(y+1), δ=S−1. The original additive clock over W(K) satisfies σ(Y)=Y+1+pP(y) mod p², where deg P=p−1 and its leading coefficient is 1. Thus its t-th translate is Y+t+p((S^t−1)/δ)P. The other arm is a Teichmüller eigenline X with residue multipliers a+t. Normalize the lifted common residue line in affine coordinates as
```
A = X(1+pℓ) B + X(a−Y+p c).
```
An arc of uncut links has a single seed, which can be extrapolated to phase zero just to name its corrections (u,v). This does not impose links across cuts. Allow arbitrary ambient corrections to both coordinate seeds and to the line. After dividing the first arm by X, normalized relative trace projects corrections to K, commuting with S and preserving multiplication by old y. Its degree p−1 is a unit; the same proof applies to any additional prime-to-p extension.

Write χ_t=([a+t]−a−t)/p mod p for the carry in the named multiplier, taking t in {0,…,p−1}. The first-digit line test at t is
```
(a+t) S^t u − S^t v = ((S^t−1)/δ)P − χ_t + (y+t)ℓ + c.
```
After applying S^(−t) its left side is affine in t. For a triple T, take nonzero barycentric weights w_t annihilating constants and linear functions; normalize so the operator A_T(z)=Σ(w_t z^(−t)) begins with δ², z=1+δ. Summing over the triple eliminates its seed entirely, giving the *common-line* constraint
```
A_T c + y A_T ℓ = (A_T/δ)P + γ_T
```
for a scalar γ_T. Here A_T/δ is the Laurent polynomial division at z=1; truncation beyond the available degree can change only a scalar ever used on P. In degree p−2, the equation already forces ℓ to have degree p−1. Indeed A_T c has degree at most p−3, whereas (A_T/δ)P starts with δP of degree p−2 and has nonzero leading coefficient.

## Two triples impose a conflicting Wronskian

For two triples with operators A,B multiply the respective equations by B,A and subtract. The P terms cancel and both operators kill the scalar carries. Multiplication by y does not commute with a shift: [S^j,y]=j S^j. Consequently
```
S(B'(S) A(S) − A'(S) B(S)) ℓ = 0.
```
The derivative is with respect to z. If k is the first power of δ at which the normalized A and B differ, the Wronskian starts at δ^(k+1), with nonzero coefficient proportional to k−2. This follows by differentiating the two leading δ² terms and their first unequal continuation. The two triples have different supports; their difference is a nonzero operator combination of the shifts from their union of u distinct addresses. The u initial Taylor coefficients, at δ=0, are an invertible binomial Vandermonde matrix (degrees 0,…,u−1). Hence 3≤k≤u−1≤p−2. The Wronskian is δ^(k+1) times a unit and kills only polynomials of degree at most k, whereas either triple requires degree p−1 for ℓ. Contradiction. This compares line choices, not seed choices; the two triples need not have shared any correction variables.

## Exact cuts and a reproducible six-mark fixture

For m≥4 marks the minimum over the original ring modulo p² is
```
max(2, ceil((m−1)/2)).
```
One cut cannot remove the original shared-seed obstruction. No arc may contain four marks, and at most one arc can contain three by the theorem. Conversely partition the marked cyclic order into linked pairs and, if useful, one triple. A sole triple admits a lift mod p²; its line then fits every linked pair and singleton by the unit pivot in the quartet cut proof. For even m the minimum holds at every precision by using only pairs on an arbitrary lifted line. This does not prove the all-depth odd case.

For p=7, primitive g=3 and λ=5 the six phases in cyclic order are (0,5,13,15,16,38) on a 42-cycle. There are 252 three-cut choices of type 2+2+2, all exact; 2,580 more of type 1+2+3 work mod 49. No 3+3 choice of two cuts works, including the normalization with degree-one carry on five marks after field extension. [Replay](https://github.com/eliottcassidy2000/math/blob/9299e470e86653cf50357f52a2a08d9430bac8e2/04-computation/project11_two_linked_triples_wronskian_20261215.cjs) checks these exact labelled cut counts and the Wronskian's leading order for pairs of triples at p=5,7,11,13,17.

The [Hesse puncture matroid](https://github.com/eliottcassidy2000/math/commit/17ef56490ac86eb97e80e35acc5a29d673108764) has exact multiplicative redundancies; here two separate reductions share one line and the noncommuting y-register records the obstruction. Cutting a clock link is not deleting an incidence row in that fixed chart. This is a scoped arithmetic model, not an identification of the source-selected Lean pivot or a global shtuka.

## One scalar names a linked triple that must fail on a proposed line

The [independent shared-slope proof](https://github.com/eliottcassidy2000/math/commit/f410e4002310ce39fbab468387f3bfa1ba7a717d) asks for a marked read that identifies a failed triple, not just a contradiction. Here is an exact one-scalar decoder, including on lines with the wrong top slope digit.

For the two operators A,B normalized to leading δ², set r_A=A c+y Aℓ−(A/δ)P−γ_A and likewise r_B. A compatible triple has zero residual. Write k for the first difference order of A,B and d=p−k−2. The Wronskian proof gives
```
[y^d](B r_A−A r_B)=λ [y^(p−1)]ℓ
```
for a known nonzero λ: multiply the leading Wronskian coefficient by (p−1)(p−2)…(p−1−k). Higher differences and all lower slope terms miss degree d. But [y^(p−2)]r_A=2[y^(p−1)]ℓ+1, because A begins with δ² and P is monic. Therefore the two named linear readouts
```
q_A = [y^d] B r_A − (λ/2)[y^(p−2)] r_A,
q_B = [y^d] A r_B
```
satisfy q_A−q_B=−λ/2, a nonzero constant, on *every* proposed line. Read only q_A. If it is nonzero, name A as a failed triple. If zero, name B. The read is one linear combination of coordinates of A's own projected residual, not joint access to both residuals. It differs from the [same-seed two-face read](https://github.com/eliottcassidy2000/math/commit/eef7314123a9e7beb5374bd7f110957fac1f416f): the triple seeds have been eliminated independently, and the additional high-coefficient term makes the shared slope cancel.

This observer takes exactly one clean read, two with one erasure, or three with one lie if repetition is allowed. Repeat q_A for the upper bounds. For the lower bounds use a line supporting A and a line supporting B (individual triple lifts exist). The other triple is impossible on each, so the required answers differ. With one query erased there is no information. With at most two (even adaptive) queries, take the first reported symbol from the first line and the second reported symbol from the other line at the resulting query; the same transcript requires at most one corruption on either line. These queries name a triple incompatible with the supplied line; they do not find a successful repartition or descend a line across primes.

### A trace-one read is strictly weaker for naming a failure

The linear decoder q_A above annihilates constants. Its trace-dual weight has trace zero, not one. The contrast with [trace-one address reads](https://github.com/eliottcassidy2000/math/commit/b066348f45b92a66d310c40a45315962c18abbd5) is sharp: no single trace-one read on either one named residual can name a failed triple on every line.

To see this, write A=T B in the additive group algebra, where T is a unit beginning with 1 and its first nonconstant term has order k−2. Vary a line already compatible with B, using Δℓ=y^(k−1). One can choose Δc with BΔc=−y BΔℓ: the right side has degree k−2≤p−4 and is in the image of B. Then r_B stays zero, while Δr_A=[y,T] BΔℓ is a nonzero constant: the first term of the operator −S T' B has order k−1, exactly the degree of Δℓ. Scaling this perturbation realizes every constant shift of r_A on the B-compatible family. Every trace-one read on r_A therefore returns zero on some B-compatible line, just as it does on an A-compatible line. The argument is symmetric. Two trace-one reads on r_A suffice, by choosing weights w_0 and w_0+w with Tr(w_0)=1 and Tr(w)=0 representing q_A, and subtracting their reports. This is a restriction to linear trace-one queries on one named residual; the one-read decoder is not contradicted.
