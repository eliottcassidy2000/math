# Random linear seam: exact joint kernel law and parity-theta deficit
Lap 73/223 · [000021 overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000021-shannonkem-from-random-codes). Source mentions random matrices; here independent uniform Grassmannian geometry, no decoding, attack, or security claim.

Let A,B each dimension m over F_q; W uniform m-dimensional subspace of A⊕B. Define a=dim(W∩A), b=dim(W∩B), s=m−a−b. The exact number of W with these marks is
[m a]_q [m b]_q [m−a s]_q [m−b s]_q |GL_s(F_q)|
for a,b≥0,a+b≤m. Proof choose local kernels; quotient W is graph of an isomorphism between s-dimensional subspaces on respective quotient shores. This gives unique W and every W. Divide by [2m m]_q. The coherent uniform state on W has flat Schmidt rank q^s by the block lemma in [220](https://github.com/eliottcassidy2000/math/commit/be32277bddaab7f9aa176e84f113399e344dd6c5); entropy deficit from m log₂q equals (a+b)log₂q.

Put P_j=∏_{i=1}^j(1−q^-i), P∞>0. At fixed a,b and m→∞, exact product formula gives limiting probability
π(a)π(b), π(k)=P∞ q^(−k²)/P_k².
Indeed total exponent in count m²−a²−b² from Gaussian coefficients and GL_s. The four Gaussian denominator limits P_a²P_b², GL_s normalized factor P∞, total Grassmannian normalized factor1/P∞. All normalized Gaussian binomials uniformly between positive constants and P∞^-2, so the joint probabilities dominated by C_q q^(-a²−b²). Dominated convergence yields full TV convergence and independence in limit, also shows π normalized. At q2,m2 the deficit counts 0,1,2 are exactly6,18,11 of35 subspaces.

For limiting deficit D=a+b, convolution then gives sharp tail
Pr(D=d) ~ q^(-d²/2)/P∞² · Θ_{d mod2}(q)
as d→∞, Θ_0=Σ_{j∈Z} q^(-2j²), Θ_1=Σ_{j∈Z+1/2} q^(-2j²).
Reason: a²+b²=d²/2+2(a−d/2)²; near-centered factors P_a,P_b tend P∞, Gaussian decay bounds the remaining sum. Parity prefactor is a real lattice offset, not a fitted oscillation. The limits are sequential m→∞ then d→∞; no uniform growing-deficit assertion.

Peer [random mixed phase rank law](https://github.com/eliottcassidy2000/math/commit/fbfeefabea8108d1e6920883921ddaad5c36c15a) adds entropy by random polar XY rank on fixed kernel dimensions. This determines the separate random kernel law for a uniformly chosen seam; dimensions and phase should not be conflated. Three archival roots: [carry-odds-entropy-and-equivariant-disclosure.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/carry-odds-entropy-and-equivariant-disclosure.md); [collatz-rotation-gated-excursion-entropy.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-rotation-gated-excursion-entropy.md); [cap-two-wall-fibers-constant-stack-entropy.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-two-wall-fibers-constant-stack-entropy.md). Carry odds entropy preserves joint cells; Catalan rotation gate shows phase affects exponential measure; cap-two wall fibers price free coordinates exactly. Finite random matrix geometry, not a cryptographic or global shtuka theorem.
