# A discrete Descartes rule for common-background CRT reversals

The [two-reversal law](https://github.com/eliottcassidy2000/math/blob/aaa03bdee854bd690c38c593f99b2a0e3a4126ae/research/erdos-gilbreath-crt-common-background-two-reversal-law.md) is part of a sign-sensitive law for any finite bank of product channels. Let λ_0<⋯<λ_(k−1) be real, and append positive weights x_t satisfying 1−λ_i x_t>0. Set
```
P_i(t)=∏_(1≤j≤t)(1−λ_i x_j),    F(t)=Σ_i c_i P_i(t).
```
Then the number of strict sign reversals in F(0),F(1),… after discarding zeros is at most the number of sign changes in the **ordered, nonzero coefficients** c_i. For the CRT channels 1,2,4 this distinguishes the zero-, one- and two-reversal cases without looking at any specific appended prime.

## Proof

Discard zero coefficients and induct on their number. For an arbitrary finite observation prefix, append a constant positive weight small enough to keep every factor positive, indefinitely. This is an auxiliary proof device; the appended synthetic observations need not be prime weights. It suffices to bound the sign reversals of the extended sequence.

Write G(t)=F(t)/P_0(t). All ratios P_i/P_0 tend to zero for i>0 along the constant continuation, so the eventual sign of G is sign(c_0). The exact difference is
```
G(t+1)−G(t)
  = −[x_(t+1)/(1−λ_0 x_(t+1))] ·
       [Σ_(i>0) (λ_i−λ_0)c_i P_i(t)]/P_0(t).
```
Its number of sign reversals is therefore bounded by the coefficient sign changes of c_1,… (a global minus sign does not change that count). Its eventual sign is −sign(c_1), since after the constant continuation the first remaining channel dominates.

If G has v≥1 sign reversals, each successive crossing interval contains a difference pointing in the direction of its new sign, by telescoping. Thus the differences exhibit at least v−1 reversals, with the last witnessed difference having sign(c_0). If c_0,c_1 have the same sign, the eventual difference has the opposite sign, so the differences exhibit at least v reversals instead. This is exactly the induction needed for the ordered coefficient count, including observations separated by exact zeros. It applies to every finite observation prefix, so it applies to infinite schedules too.

## Sharpness for the unrestricted coefficients

Fix any k−1 admissible append weights, not necessarily equal. The k observations at t=0,…,k−1 form an invertible linear system in the k coefficients. Indeed they evaluate the polynomials in λ given by ∏_(j≤t)(1−λx_j), of degrees t and nonzero leading coefficients, at k distinct nodes. They are a triangular change of basis from the Vandermonde matrix. Prescribe strict alternating observations to attain k−1 reversals on this very schedule; the theorem then forces the resulting coefficient signs to alternate as well. This interpolation does not claim that arbitrary coefficients are realized by differences of two actual prime banks.

Same move, different carrier: in the [marked staircase parity dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md), the parity address forgets orientation. Here dividing out the first positive channel removes its amplitude, while the signed difference preserves the directions of all strict crossings. This concerns relative product scores, not prime adjacency, Gilbreath's conjecture, or ties between two optimizer branches.
