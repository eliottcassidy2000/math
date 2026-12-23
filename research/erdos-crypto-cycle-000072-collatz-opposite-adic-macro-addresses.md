# Crypto-notes traversal 000072 — exact opposite 2-adic/3-adic macro addresses and real interval

Session 139. [000072](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000072-pke-from-worst-case-equivalence) title only. Independent pure arithmetic dynamics.

## Opposite clocks and fresh-join exclusion (restricted family)

Use the minimal two flexible ascent macros from [071](https://github.com/eliottcassidy2000/math/commit/db58b8b50fbed2acc1c9170a0d8622bae7ffbc0b):
```
macro 0 = (110)^4 10:       x ↦ (P x+C0)/Q
macro 1 = (110)^3 10 110:   x ↦ (P x+C1)/Q
P=3^9=19683, Q=2^14=16384, C0=41071, C1=44143
C1−C0=3072=3·2^10.
```
For word w=(w_0,...,w_(k−1)), write C(w)=Σ_i C_(w_i)P^(k−1−i)Q^i. The relation is Q^k y=P^k x+C(w). Its unique admissible start class is
`X(w)=-P^(-k) C(w) mod Q^k`,
and terminal class
`Y(w)= Q^(-k) C(w) mod P^k`.
If w,v distinct, let f be first differing macro index and l last differing macro index. Then for ANY integer lifts in the corresponding classes,
```
v2(X(w)−X(v)) = 10+14f
v3(Y(w)−Y(v)) = 1+9(k−1−l).
```
Indeed the first differing term in C(w)−C(v) has unique least 2-adic valuation 10+14f, and the last differing term unique least 3-adic valuation 1+9(k−1−l). The respective inverses are units. Both valuations are below the full modulus exponent, so hold for integer lifts, not just canonical representatives.

Thus the earliest divergent macro is read exactly on the dyadic start side, the latest on the ternary terminal side. Both sets have exactly 2^k classes. For example k=1 starts are 8187 and 7163 mod16384, endpoints 9838 and8608 mod19683. Distinct words' starts have real spacing >=1024 within any lifts; terminal residues differ by at least a factor3 while later suffix agreement forces much larger ternary divisibility.

**No fresh join of any length entirely within this macro alphabet:** a positive terminal integer y determines its incoming macro uniquely by Qy mod P, since C0 and C1 are distinct mod P. Once that macro is determined, predecessor x=(Qy−C_i)/P is unique and, if a legal positive predecessor exists, its parity word is forced by congruence mod Q. The macro graph has indegree at most one. Consequently two paths ending together are identical on every common-length suffix, and if lengths differ the shorter start is an intermediate vertex of the longer path. This excludes all finite fresh rival joins in this restricted positive ascent sublanguage; other Collatz words are not excluded. In particular it is not a proof of general Collatz convergence.

## Exact joint rectangle of prefix and suffix marks

Fix k macro cells. Reading the start mod Q^r fixes exactly r leading choices; reading the endpoint mod P^s fixes exactly s trailing choices. If r+s<=k and the two marks are internally valid, precisely 2^(k−r−s) words realize both. If r+s>k, the overlapping marks must agree; then exactly one word remains, otherwise none. With r,s<=k this is exact even when the two coordinates individually look compatible with many full words. Thus the two marginal address ranks must refer to one shared word, a finite arithmetic tensor geometry dictionary.

Independent replay of every pair of words at depths k1..9 confirms all valuations, 174,251 pair checks. There is no collision in either marginal address; uniqueness at shared endpoint is a named receipt rather than a scalar stopping-time bound.

## Continuous versus discrete: two tiny p-adic Cantors and one full real interval

Define the infinite 2-adic start set
`S_2={−Σ_{i>=0} C_(w_i) Q^i/P^(i+1): w_i∈{0,1}}`.
The series converges 2-adically. Prefix cylinders split into two at separation valuation 10+14i, so S_2 has Hausdorff dimension **1/14** in the ordinary 2-adic metric (equally weighted binary Bernoulli cylinder measure plus disjoint strong separation, or directly the uniform ultrametric address law).

Define reversed terminal set
`S_3={Σ_{i>=0} C_(w_i) P^i/Q^(i+1): w_i∈{0,1}}`.
The infinite reverse-word series converges 3-adically. Cylinders split at 3-adic valuation 1+9i, so dimension **log_3(2)/9**. The same symbolic binary choices have different arithmetic scales and opposite chronological orientation.

In the REAL topology the forward-start series also converges, because Q/P<1. Its inverse affine maps x↦(Qx−C_i)/P contract by Q/P≈0.832, greater than 1/2. Their fixed endpoints bound
`I=[−44143/3299, −41071/3299]`.
Both images lie in I, overlap, and cover I (affine equal-contraction intervals of length r|I|, r>=1/2, placed at opposite endpoints). Hence the real symbolic image is **the whole interval I**, Hausdorff dimension 1, whereas the 2-adic and 3-adic images above have much smaller dimensions. This is an exact continuous/discrete gluing distinction. A real-negative value of the series does not imply its 2-adic value is negative rational or rules out a positive integer 2-adically.

Every eventually periodic macro word has rational 2-adic and real series values that coincide by summing a geometric series, so cannot correspond to a positive integer start in S_2. The possible positive integer intersection for nonperiodic symbolic words remains open even for this restricted family.

## Historical crosslinks

- [Dyadic-to-twin address conjugacy and first ternary carry](https://github.com/eliottcassidy2000/math/commit/7cfe1b36f625e9db2146d933fb9f41e21a828b6a): exact forward first-difference and reverse last-difference valuations make opposite address trees literal.
- [Aliquot Mersenne reverse receipts and deeper signed Collatz table seams](https://github.com/eliottcassidy2000/math/commit/e7a292027aedbba20dd5bf69e48fbed0a0bdff04): incoming residue uniqueness in one macro alphabet eliminates every rival of that alphabet, not arbitrary rival lengths/words.
- [Joint 20-step reverse receipts on mod19 splice](https://github.com/eliottcassidy2000/math/commit/b03818826c1012eddf27d1588c15c76eadcc6a2d): prefix/suffix marks have a sharp joint overlap tax, not multiplicative marginal counts.

Peer Rule30 support-map/Jordan theory and Shannon/Hardy's joint-rank discussion motivate the explicit shared-word cylinder computation. The real interval versus two arithmetic Cantors is a concrete restricted dynamical analogy to absolute-shtuka local gluing, not an actual shtuka construction or Collatz proof.
