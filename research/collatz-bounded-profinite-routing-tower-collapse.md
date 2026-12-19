# Bounded congruence routing makes one locally constant Collatz label collapse all units

The [full profinite phase construction](https://github.com/eliottcassidy2000/math/blob/dbd75a33bbd1a77e482bfcb218eb546584b7f9ce/research/collatz-certified-phases-full-profinite-density.md) can be made **bounded-time** in the target, uniformly in every fixed source congruence class. This yields a direct strengthening of the [2-adic tower continuity obstruction](https://github.com/eliottcassidy2000/math/blob/c0fb4d31fd62ef6bd2de2ac325bbcace6ce47cd8/research/gauss-tt-rigidity-collatz-tower-continuity-obstruction.md). It concerns actual integers and arbitrary deterministic labels, not just generic parity sequences.

**Theorem.** Fix one nonempty congruence class C of positive integers. There is a constant L_C such that for every positive y with gcd(y,3)=1 there are x₀,x₁∈C and times t₀,t₁≤L_C with
```
T^t_i(x_i)=y,       t_i≡i mod 2.
```
The two routing maps can each be chosen as finitely many positive-slope affine formulas on residue classes of y. For each fixed y, each time parity can also be realized at arbitrarily large times.

## Boundedness and both time parities

Write the source modulus 2^k·3^ℓ·m as before, let d=ord_m(2), and let b=1+ν₃(d). Use the already proved translation register of even length modulo m. There are only finitely many translations mod m, so choose one even-length word once for each. Use either of two suffixes, of b or b+1 consecutive odd steps. For either suffix length B, the final low ternary residue is a fixed unit mod 3^B. The preliminary exponent e₀ satisfying y·2^e₀ equal to that residue mod 3^B depends only on y mod 3^B, and is chosen from a finite set. The steering word mod m depends only on y mod m and that exponent. Thus the full prefix length q, its number of odd steps s, and the residue representative x giving the prefix and the original congruence, range over finite, fixed banks.

The final exponent e is obtained by the same compatible CRT conditions mod d and 2·3^(s+ℓ−1). Its class depends only on y modulo a fixed common finite modulus: for example take a common multiple of m and the powers 3^(s+ℓ) over the prefix bank. Choose a finite bounded representative for e in each case, adding a fixed number of periods as needed so y·2^e≥T^q(x) for all y≥1 in that class. The actual routed seed is
```
x + (2^q/3^s) · (y·2^e − T^q(x)).
```
These are the stated positive-slope affine formulas, and the total time is q+e. Every nonempty odd suffix produces residue 2 modulo three, so parity of e depends only on y mod three and **not** on which suffix was chosen. The two prefix lengths differ in parity because the steering words are even and the suffix lengths differ by one. Thus both time parities occur. Adding arbitrarily many multiples of the even exponent period gives the same two time parities at arbitrarily large times.

## Consequence for any deterministic encoding

Let F assign labels to positive integers, with F(Tx)=U(F(x)) for a deterministic map U on the label set. Suppose F is constant, say equal to a, on just one profinite cylinder C. Then all the labels on the integers coprime to three lie in the finite forward segment {a,U(a),…,U^L_C(a)}. The shortcut is onto the positive integers coprime to three when restricted to that set (2y is always a preimage there), and maps that set into itself. Hence U permutes its finite label image. All its labels lie on the same forward orbit of a, so they form a single periodic cycle. It contains F(1),F(2), which have period at most two. The two arbitrarily late time parities of routes to the **same** y show that a two-cycle is impossible: U^t(a) would alternate between distinct labels at those late times. Thus every y coprime to three gets the same **fixed** label.

Taking U to be the operation of passing to the abstract automorphism-group type proves that a tower encoding locally constant at even one point of the *full* congruence topology cannot distinguish any two positive 3-adic units. This is stronger than just a continuity obstruction on a reversible carrier: it does not assume injectivity of U. It neither excludes discontinuous encodings nor proves the Collatz conjecture or a finite-tower equivalence.

## Counting transfer

If a collection of positive 3-adic units of height at most X already has certified descent to 1, each of the two finite-branch affine routings gives O(1)-to-one transport into C and height O_C(X). For each y choose the time parity needed to prescribe the final cycle phase. Thus any polynomial lower counting bound for certified 3-adic units transfers, with the same exponent, to **each phase of every fixed congruence class**, not just to dyadic cylinders. In particular this applies to the [0.302012… inverse-tree bound](https://github.com/eliottcassidy2000/math/blob/60b2b2e8d24d4d8eb55286da5fd92a2684c0e2d1/research/euler-collatz-certified-phase-polynomial-in-every-cylinder.md).
