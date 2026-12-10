# Exact 2-adic image of the five-offset Pollock moment map

For y∈Z_2^5 with sum zero put A(y)=Σy_i²/2 and B(y)=Σy_i³/6. Both are integral: A=-e₂ and B=e₃/2, with e₃ even since the number of odd coordinates is even. This completes the prime omitted in the [odd-prime joint chart](https://github.com/eliottcassidy2000/math/commit/b757a5c238203b0c91adb24fc1b1a3b4467ec6bb). The image below is local and does not claim an integral short-box witness.

## Exact decision procedure

Take the union of these three branches (a failed branch does not exclude another).
1. **All even.** Require 4|A and 8|B and apply the whole test to (A/4,B/8). The pair (0,0) is accepted directly.
2. **Exactly two odd.** Accept precisely A−2B≡1 mod 4.
3. **Exactly four odd.** Require A−2B≡2 mod 4. Put V=(A−2−2B)/4. Accept if B is odd or V is even. In the remaining class (B even, V odd), run the following chart at (c,d)=(1,2) or (-1,2).

For the nested chart (c,d), where c is odd and d≥2, define
`U=(B+10c³)/2^(d−1),   W=(A−10c²+(2/(3c))(B+10c³))/2^(2d).`
Reject this chart unless U,W∈Z_2. Accept if either U or W is odd. If both are even, test its two children (c,d+1) and (c+2^d,d+1).

For exact input, the nested search terminates unless 10B²=A³. On that curve the four-odd nested branch is accepted exactly when A=10c² and B=−10c³ for an odd c∈Z_2. This condition can be checked with c=−B/A (the zero pair is already handled). Indeed a chart surviving at depth d satisfies A≡10c² mod 2^d and B≡−10c³ mod 2^(d−1), hence 10B²−A³ is divisible by 2^(d−1); an infinite branch converges to an odd c with those exact moments. Conversely the tuple (c,c,c,c,−4c) realizes them. For a fixed finite precision the allowed residue tree can also be used directly.

## Proof of the primitive charts

For exactly two or four odd coordinates, permute them into the first positions and use, respectively, Y=(1,−1,0,0,0) or Y=(1,1,−1,−1,0), with moments (A₀,0), A₀=1 or 2. Write y=Y+2z with Σz_i=0. Define U=B(y), V=(A(y)−A₀−2B(y))/4. These are integral polynomials in four free coordinates over Z_2. In particular, with the fifth z coordinate eliminated by the sum constraint their reductions are
`U ≡ Σ Y_i² z_i,`
`V ≡ A(z) + Σ ((Y_i−Y_i²)/2) z_i − Σ Y_i z_i²    (mod 2).`
Here A(z)=−e₂(z); the dropped cubic term comes from (2/3)Σz_i³. Thus A−A₀−2B must be divisible by 4. On the tangent space Σdz_i=0, the two derivative rows mod 2 are represented by Y² and z+(Y−Y²)/2. The rows have rank two exactly when the latter vector lies outside the span of the constant vector and Y².

The following table gives the indices of rank-two points for (U,V)=(0,0),(0,1),(1,0),(1,1), respectively; choose the four free coordinate bits from the binary digits of the index, least significant digit first, and set z₅ to minus their sum. A representative in every nonempty entry lifts by the two-output Hensel lemma (fix two free coordinates with invertible remaining Jacobian).
 
| Y | 00 | 01 | 10 | 11 |
|---|---:|---:|---:|---:|
| (1,−1,0,0,0) | 0 | 4 | 1 | 2 |
| (1,1,−1,−1,0) | 0 | none | 1 | 4 |

In the second row the only solutions to (0,1) over F₂ are indices 3 and 12; these are the two cases with all four odds congruent to −1 or +1 mod 4 and the fifth coordinate divisible by 4. This gives the two initial nested charts. The calculations are only a 16-point test per row using the formulas above.

## Proof of every deeper chart

On y≡(c,c,c,c,−4c) mod 2^d set y=(c,c,c,c,−4c)+2^d w with Σw_i=0 and A₀=10c², B₀=−10c³. Expanding the two moments gives U,W as integral polynomials, with
`U ≡ w₅,   W ≡ A(w)+w₅²    (mod 2).`
For clarity, the linear parts of A−A₀ and B−B₀ are −5c·2^d w₅ and 15c²·2^(d−1)w₅. They cancel in W; the remaining polynomial is
`W=(5/3)(A(w)−w₅²)+(2^d/(3c))e₃(w).`
The formal derivative of U reduces to dw₅. Restricted to dw₅=0 and Σdw_i=0, the derivative of W is the dot product with (w₁,w₂,w₃,w₄); it vanishes just when those four entries are all equal mod 2.

If U is odd, the first four entries have odd weight (one or three); the two weights give both W values and both are regular. If U is even and W odd, weight two gives a regular lift. If U,W are both even, the first four entries are all zero or all one mod 2 and w₅ is even. More precisely, writing y₁,…,y₄ modulo 2^(d+1) yields the two common residues c or c+2^d; the fifth coordinate is determined by the sum constraint. These are exactly the two children. Iteration plus completeness of Z_2 supplies the necessary and sufficient test.

## Scalar projection

For any M,K∈Z_2, put B=K−3MA. The two-odd branch reduces to (1+6M)A≡1+2K mod 4; the coefficient is always odd. Therefore every scalar K is locally attained even within that single primitive chart. The new 2-adic restrictions are genuinely joint: for example neither a mod-4 test on A alone nor a scalar 3MA+B test distinguishes the nested four-odd cases.
