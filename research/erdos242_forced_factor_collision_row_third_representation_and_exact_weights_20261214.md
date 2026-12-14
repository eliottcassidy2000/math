# Collision rows carry a forced third representation and an exact weight law

[Euler’s minus-phase formula](https://github.com/eliottcassidy2000/abstract-structures/commit/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4) gives arbitrary positive full counts on clean direct rows, but a collision row has a mandatory divisor block. Keeping that block leads to two results: **a genuine cross-collision generally has a third representation even before amplification**, and the complete full-count law is computable from two signed reads of its forced block.

## 1. The automatic third representation

Suppose r=2w+1 is a common direct and companion residual: P≡−1 mod r and 2w divides X=(P+r)/4. Put N=PX. The direct factor pair in \((rY-N)(rZ-N)=N^2\) is \((X,P^2X)\); the companion pair is \((2wN,N/(2w))\). There is also
```
(P w², P X²/w²).
```
Both factors are integers, their product is N², and both are −N modulo r since X≡−1/4 and w²≡1/4. Thus they give an actual representation, not another read of the same prime count. The third pair has P-valuation (1,1), distinct from the direct (0,2) pair. It matches the companion pair only if X=2w³ or X=w/2, from comparing their normalized ratios; the second is not integral. In particular **every such collision row has at least three representations once P is sufficiently large for its fixed w**. The exceptional equality at X=2w³ matters for finite inputs; no universal three-row assertion is made without the size qualifier.

## 2. Complete count at a fixed forced block

Suppose P>r, P≡−1 mod r, and
```
X = B · q^a · λ^e · T
```
with q,λ,T distinct primes outside B and P; q≡1, λ≡−1 mod r. B is the actual forced block, coprime to r. Let ξ range over the **labeled** centered divisors of B², meaning ξ=f/B with f|B² counted once even if residues coincide. Write U=(4B)⁻¹ mod r. For z=0 define C₀ as the count of ξ with ξ=±1 mod r and D₀ as their signed count (plus for +1, minus for −1). For z=±1 define C₁ as the count over both z of ξU^z=±1, and D₁ as its signed count. Then the *full unordered representation count* is exactly
\[
 (2a+1)\,\frac{3(2e+1)(C_0+C_1)+(-1)^eD_0-D_1}{4}.
\]

Indeed the centered exponent x of P lies in {−1,0,1}, the centered exponent y of λ in [−e,e], and that of T is z∈{−1,0,1}. The q coordinate is invisible and gives 2a+1. Since T≡(−1)^{e+1}U, any eligible factor has ξU^z=±1. For a sign σ of ξT^z after the T adjustment, the required equation is \((-1)^{x+y}σ=-1\). Among the 3(2e+1) pairs (x,y) its solution count is \([3(2e+1)+(-1)^eσ]/2\). The sum of the effective signs is \(D_0+(-1)^{e+1}D_1\). Factor inversion then divides by two, with no fixed point because N is a unit and r is odd. This proves the formula without assuming an unmarked factorization law.

For e of either fixed parity, increasing it by two increases the core count by exactly 3(C₀+C₁). Thus the available full counts form two explicit arithmetic progressions, independently multiplied by an arbitrary odd factor. This does not say every integer weight is attainable at a forced-factor row.

## 3. Clean collisions: the sequence begins 3, 11, 18, 26

If w is prime, r=2w+1>17, and the forced block is exactly B=2w, then U=−1/4 and \(ξ=(-1)^b2^{a-b}\) with a,b∈{−1,0,1}. No nonzero power of 2 of exponent magnitude at most four is ±1 mod r. Therefore ξU^z can equal ±1 only at a−b=2z. This gives (C₀,D₀,C₁,D₁)=(3,−1,2,2), so the exact count is
\[
    (2a+1)\,\frac{30e+13-(-1)^e}{4},
\]
where a here denotes the exponent of q. In particular with neither private prime present there are **exactly three**, so the unconditional lower bound in §1 is sharp. Example: w=11, r=23, P=34913 and X=8734=2·11·397. The three unordered remaining-denominator pairs are
```
(13258212,462883955556)
(13860461,304930142)
(13441505,970232270)
```
and no fourth pair satisfies the divisor congruence. The example is about this row, not its being first.

## 4. Keeping an actual named bank, conditionally

Fix a finite companion-collision bank with modulus M, make M divisible by every selected residual of the collision bank, and retain P≡−1 mod its odd part and P≡1 mod 8. Put into a finite frozen prime set all primes of M, 2, and the primes up to the number of affine forms. At each odd prime already in M, freeze the valuations of P+r at their values at P=−1; at each other frozen odd prime freeze them at P=1. At 2 use any chosen compatible lift of P≡1 mod 8 that avoids P+r=0 to the needed finite depth. This gives a fixed B_r for each row as the frozen prime part of X_r. Those blocks may be larger than r−1, and they cannot safely be omitted from the formula.

Now choose q_r,λ_r fresh above all residuals, mark their exact valuations by CRT, and require \(T_r=X_r/(B_r q_r^{a_r} λ_r^{e_r})\) prime for each selected row. At every frozen prime the normalized cofactor is a unit by construction. At a row-private prime its own cofactor is a unit by the final lift digit, and each other numerator sees a nonzero difference of residuals. Elsewhere slopes are units and the number of forms is less than the testing prime. Dickson gives the simultaneous prime inputs and cofactors. Their original named collision graph stays intact since the bank congruences were never changed. If the hard progression P≡1 mod 840 is desired, require M coprime to 105 and include 3,5,7 in the neutral frozen set. No unrestricted existence or least-row claim follows.

The new triangle of factorizations compares with the [Brocard divisor involution](https://github.com/eliottcassidy2000/math/commit/5528638aca20fdd694e28333f4ec9f3ca29569e8), the [universal three-row Pollock seam](https://github.com/eliottcassidy2000/math/commit/8301375e74f783f8e67012adddcefdf1ecc715c9), and the [three-cycle tournament split by sole exits](https://github.com/eliottcassidy2000/math/commit/1df3d50e930d83c0a98c07cac76f44a6d9ff48fb). These suggest, respectively, preserving the involution, looking for an exact third unit operation, and distinguishing a named count from the whole fiber.

## 5. Sharp clean-hard weights and a valuation saturation law

[Shannon independently obtains the hard-progression floor and companion control](https://github.com/eliottcassidy2000/math/commit/cdfc8ac7d395ad892f68cec435ef6a43706a72f0). The forced factor 3 makes the three explicit templates distinct immediately in that setting: normalized ratios P and 2w have 3-valuation zero, but X/w² has positive 3-valuation (assuming w≠3), so the latter is not either of the first two or their inverses. The following formula explains when deeper forced valuations matter.

Let w be prime, r=2w+1, P≡−1 mod r, and take the fixed block \(B=2^\alpha3^\beta w^\gamma\), where \(\gamma\ge1\), \(\alpha,\beta\ge0\), and the base primes are distinct. Use the same private primes q,λ and remaining prime cofactor T as in §2. Put
\[
 h=\min(\alpha,\gamma),\qquad g=\min(\alpha,\gamma-1),\qquad C=2h+4g+3.
\]
If \(r>2^{\alpha+\gamma+|\gamma-\alpha-2|}3^{2\beta}+1\), the **entire** count is
\[
 (2a+1)\frac{3(2e+1)C+(-1)^{e+h}-2}{4}.
\]
In particular the forced 3-depth β is invisible until a modular alias becomes possible. At fixed γ, increasing the 2-depth past γ also buys no new representations within this chart. This is a small-prime valuation saturation theorem, not a claim that arbitrary residue phases share the same law.

**Proof.** In §2 write \(\xi=(-1)^b2^{u-b}3^v\) using w≡−1/2 mod r, with \(|u|\le\alpha, |v|\le\beta, |b|\le\gamma\). Also \(U=(-1)^\gamma2^{\gamma-\alpha-2}3^{-\beta}\). The stated size bound rules out an accidental congruence between a nontrivial signed power of 2 and 3 and ±1, by clearing denominators. Thus \(\xi U^z=\pm1\) becomes exactly \(v=\beta z\), \(u=b+(\alpha+2-\gamma)z\). At z=0 the interval is −h≤b≤h, giving \(C_0=2h+1\) and \(D_0=(-1)^h\). For z=1, b runs from \(\max(-\gamma,\gamma-2\alpha-2)\) to \(\gamma-2\). Both end parities agree with γ; there are 2g+1 entries. The z=−1 interval is its negative. Consequently \(C_1=4g+2\) and \(D_1=2\), independent of the number of entries because each interval has signed imbalance one. Insert these in §2.

For a clean hard-progression collision B=6w these are h=1,g=0 and the sequence is again 3,11,18,26,… (times 2a+1). Here is an independent literal hard-progression example: w=131, r=263, P=498672721 and X=124668246=6·131·158611. All the indicated variable factors are prime by trial division and P≡1 mod840. The only three pairs are
```
(236415251626169,1717468372931830134)
(237284936851593,62168653455117366)
(236382713231124,117877610804327306968404)
```
They are forced by the exact factor count, not inferred from how many templates were built. Under Dickson, freezing these valuations and a single cofactor prime gives the indicated infinite families as in §4; the exact count and the concrete example require no conjecture.
