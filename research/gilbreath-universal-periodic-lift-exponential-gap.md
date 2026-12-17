# Universal periodic Gilbreath lift with only exponential gap inflation

The [universal periodic lift](https://github.com/eliottcassidy2000/math/blob/46ff76a58d4609c2a577a7c5e0252f4648262011/research/gilbreath-wheel-marked-periodic-lift-all-fixed-depths.md) works uniformly on all four-site wheel tapes but uses base powers of size exp(O(R²)). The [causal refinement](https://github.com/eliottcassidy2000/abstract-structures/blob/cef0b03470cc7030d79caf785f32374f3d570db6/research/gilbreath-causal-exponential-nonzero-wheel-lift.md) is exponentially cheaper, by adapting to the tape. Here we retain a **single periodic correction for all tapes**, of amplitude O(Q R 4^R), making the bound on actual gaps O(Q² R 4^R).

Fix Q odd and target depth R≥3, and let L=R+1. Give each of the L phases an integer mark chosen independently and uniformly from {0,...,B−1}, where B=1+10L·4^R. Set K=1+4QB (odd and 1 mod Q), and transform all base tapes by the same prescription
```
P'_i = K P_i + 2Q mark_(i mod L).
```
This keeps parity and all residues modulo Q. Also, the perturbation in a gap has size ≤2Q(B−1), and in a signed second difference it has size ≤4Q(B−1). These are strictly below K, so the positive gaps and nonzero signed second differences retain their signs, irrespective of the chosen marks.

At level r≥3, a base window of r+1 vertices is specified, up to translation, by its initial half-gap (at most 15 choices: the full return construction writes G=2Q+a+Qb, |a|≤2, |b|≤1), its initial parity, and r−1 sign steps. Thus there are at most 30·2^(r−1) relevant local profiles, even as tape length goes to infinity. We can harmlessly overcount by allowing all of those profiles and all L start phases.

For each such profile and phase, expose every mark except the one at the right endpoint. It occurs only once in this window because r+1≤L. The level-r endpoint cell applies r successive maps u↦|u−a_j| to that unfixed right endpoint. At most 2^(r−1) real choices can make the resulting value zero: the last map requires one target input, and each earlier map has at most two preimages. The marks enter affinely and injectively at the endpoint. Thus the probability of failure of this window is at most 2^(r−1)/B. The total failure probability is at most
```
(30 L/B) ∑_(r=3)^R 4^(r−1) < 10 L·4^R/B < 1 .
```
There exists one vector of L marks with no failures on any of the profiles. A finite search over marks and this finite profile bank gives a deterministic choice if needed. The physical gap bound follows by applying K to the original bound 6Q+4 and adding at most 2Q(B−1).

Thus the causal and universal methods have the same single-exponential type of height dependence, with different constants and information requirements. The crucial restriction is to count *local tape profiles*, not all formal sign assignments in a depth-R triangle. This is a wheel-side result; the finite prime realization remains conditional, and the leading edge at 2 is not addressed.
