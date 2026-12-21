# The second digit is the final existence test for a Moore eigenleg

This is a conditional structural calculation on a degree-57 Moore graph, not a proof of its existence or of a weight-76 shadow. The [marked support atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/245f7ab3326c90b2d8a1343afaeebbbab0e1b010/concepts/marked-path-jet-comparison/moore-odd-eigenleg-85-variance-and-triple-cost.md) keeps the support and exact opposite coefficients; the [two-rail Pythagorean plane](https://github.com/eliottcassidy2000/math/blob/7ee891539f783ba93698d2d614e6f37342e5bc87/research/gauss-moore-weight76-integral-rail-plane.md) keeps the exact eigenprojections. The distinction matters: here we certify existence of a lifted eigenvector, not that it remains sparse.

Work in the sum-zero integer lattice W. Set B=A+8I and C=7I−A. Then B+C=15I, BC=0, B²=15B, C²=15C. They project, after division by 15, onto the +7 and −8 spaces respectively. Fix p=3 or 5.

**If a shadow lifts to either named eigenleg modulo p², it lifts to an exact integer eigenvector with that same residue modulo p.** More generally a vector x with Bx≡0 mod p^j, j≥2, is p-adically congruent modulo p^(j−1) to the exact −8 vector x−Bx/15. There is an integer version with the same agreement: write m=15/p, and choose an integer c with cm≡1 mod p^(j−1). Then
```
y = c (m x − Bx/p) = c Cx/p
```
is integral, By=0, and y≡x mod p^(j−1). Swap B and C for the other leg. Any mod-p^j solution with eigenvalue +7 or −8 lies in the sum-zero slice because applying A²+A−56I=J gives Jx≡(λ²+λ−56)x=0 modulo p^j. In particular at five one cannot divide by the Moore order or the constant eigenvalue gap. It can therefore be represented by an exactly sum-zero integer x. This proof is uniform in support and does not reuse the incorrect proposed lift discussed in Slack.

A second characterization tracks overlap of the two eigenshores. Let L_+=ker C on W_p and L_−=ker B on W_p over the p-adic integers, and use a bar for reduction mod p. Then
```
bar(L_+) ∩ bar(L_−) = im(bar B) = im(bar C).
```
One inclusion follows because B and C take values in the opposite kernels and bar C=−bar B. For the reverse inclusion, write u∈L_+, v∈L_− with same reduction. For w=(u−v)/p in W_p, Bw=(15/p)u, which supplies that reduction. The residue mark is thus a precise overlap, not a statement that the two real eigenspaces intersect.

Equivalently the only nonzero local Smith factors of B or C have valuation zero or one: B acts as 15 on its saturated image L_+, so pL_+⊂B W_p. If r=rank(bar B), d=rank L_− and b=rank L_+, a fixed shadow that passes the second-digit −8 test has exactly p^((j−1)d+b−r) solutions modulo p^j for every j≥2 (multiply the independent Smith-coordinate counts). Among these, exactly p^((j−1)d) are reductions of truly integral-at-p eigenvectors. This distinguishes existence of a full lift from the stronger statement that every chosen finite lift can be extended.

For the specific 76-site equality candidate, Bs=9s+3t and u=3s+t is a +7 eigenvector. The condition from [Hadamard's correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797878112755659), that t belong to im(bar B), is now a necessary and sufficient test for **an actual integer −8 eigenvector** reducing to s, not just for a mod-nine repair. His complementary obstruction to +7 remains. The [20 new site bound](https://github.com/eliottcassidy2000/math/blob/18a5dee96d7bfe8b6ad1ea43e9dd0f43ec0cf6e0/research/heraclitus-moore-odd-equality-mod9-new-site-cost.md) applies to every exact lift, but existence and optimal support are still open.
