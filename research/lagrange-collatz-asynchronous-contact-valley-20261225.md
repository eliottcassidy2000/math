# A physical valley is forced by a near-tariff asynchronous contact

Take adjacent positive starts x,x+1. Each follows the ordinary shortcut Collatz map to the two adjacent endpoints, along potentially different lengths h₁,h₂≤H. Assume both slopes s_i=3^k_i/2^h_i exceed one and differ. This complements the [relaxed unequal-clock tariff](https://github.com/eliottcassidy2000/each-problem/commit/cb01aa8d9c532526f59757987d3fda4d7131b722) with constraints on the actual words.

Set Λ=log(s₂/s₁). Let m be the smallest even departure site on either history; there is one since one input is even. Then
```
|Λ| ≤ 2/x + 2H/(m+1).
```
Indeed the shifted variable u+1 grows by exactly 3/2 on an odd departure. On an even departure it grows by (1/2)(1+1/(u+1)). Hence the endpoint shift divided by the input shift and the affine slope is the product of the even-site factors. The log ratios of the two shifted starts and the two shifted endpoints are each at most 1/x in absolute value: they are consecutive, and expansion and the positive carry put the endpoints above their own starts. Taking logs and bounding only the even correction factors proves the claim. In particular m+1≤(2H+6)/|Λ|, since m≤x+1. The fixed-base linear-forms lower bound cited in the peer's proof implies some **even** site is O(H^(κ+1)), with the same effective absolute κ. This is an actual low site, not a carry extremum obtained by independently choosing the two words.

There is a chronological tariff. On the leg that visits m at time τ, let a be the odd departures before that visit and b the even departures from that visit onward. Write λ=log₂(3/2) and γ=1−log₂/log₃. Before m the affine carry is nonnegative, so τ≥log₂(x/m)+a log₂3. After m each odd departure multiplies u+1 by 3/2, and each even departure multiplies it by at most 2/3 (u≥2). Therefore h−τ ≥ log₂((x+1)/(m+1))/λ+2b. Adding and applying the small-site bound yields
```
H ≥ (log₂ x)/γ + a log₂3 + 2b − O(log(2+H)).
```
Here 1/γ=1+1/λ. In particular, if a contact approaches the relaxed minimum H≤(log₂ x)/γ+O(log H), one actual parity word differs from its falling-then-rising word 0^τ 1^(h−τ) in only O(log H) positions, and both sides of its cut have lengths determined to O(log H). Larger mismatch horizons need not have that shape. None of these bounds shows that the necessary shape is realizable or impossible with the adjacent companion; the global question is open.

Archive comparisons: [affine timing](https://github.com/eliottcassidy2000/math/commit/a8d7366ece609c0b1cd6788966ea0f93bfe3147b) separates the timing parameter from an actual hit; [Vandermonde truncation](https://github.com/eliottcassidy2000/math/commit/9d6415f4d0234b6d4f711e6bb2f93275d4de4144) distinguishes a low-order projection from the omitted shape information; [reverse-Markov extrema](https://github.com/eliottcassidy2000/math/commit/0be63cfa6bd5b8628b9d816a9e2390bce6a2f2b0) keep the extremal marked site rather than replacing it by a typical location.
