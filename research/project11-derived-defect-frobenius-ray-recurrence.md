# Frobenius-ray recurrences on the ordinary derived gluing defect

[Euler's completed reduced product](https://github.com/eliottcassidy2000/math/blob/db9d0dc33030cfeb4253767d83b95f73f48e019a/research/euler-project11-derived-defect-completed-product.md) describes the underlying ordinary defect. Its marked exponent coordinates also carry an invertible shift by one power of p. Although a polynomial invariant cannot survive all precisions, the derived defect has explicit stationary and twisted-stationary modes under this shift.

Write each positive exponent as n=ρ p^j with p∤ρ, and use the same notation for primitive rays of multiple exponents. Let W be the weighted sequence module from [the derived-defect calculation](https://github.com/eliottcassidy2000/math/blob/a059dca165ac61c7cf92ace0939d7981a81d8074/research/project11-common-invariants-derived-gluing-defect.md), and D=W/c₀. Thus a sequence modulo p^r lies in W iff only finitely many coordinates are nonzero on every bounded set of depths j. Define the pullback shift
```
(Fa)_(ρ,j)=a_(ρ,j+1).
```
It preserves W and c₀. The reverse shift with zero at depth zero is an inverse on D, because the surviving depth-zero discrepancy is already in c₀ by the bounded-depth condition. This is a reindexing of ordinary coefficients, not a claim about a geometric Frobenius construction.

**Exact recurrence theorem.** If P(T)=a₀+a₁T+⋯+a_dT^d with a₀,a_d units in Z_p and d≥1, then
```
0 → c₀({primitive rays}, Z_p^d) → D --P(F)--> D → 0
```
is exact. The left map extends each initial d-vector along its own homogeneous recurrence on that ray. In particular F−1 is onto, and its fixed classes are precisely the restricted families of ray-constant sequences. For F−u with nonunit u, the map is instead invertible by p-adic completeness and the geometric series for 1−u F^(−1).

## Forward solutions and backward matching

For surjectivity, choose any representative of the target in W. On each ray give the unknown sequence zero initial d-vector and solve the inhomogeneous recurrence forward using a_d^{-1}. At a bounded depth the solution depends on only finitely many input depths on that same ray. Hence modulo any p^r only finitely many rays contribute to the solution there. This is exactly the weighted condition, so solving on W gives surjectivity on the quotient. This procedure need not give a well-defined right inverse on classes, and none is claimed.

For the kernel, let an element a of W satisfy P(F)a∈c₀. At each finite precision p^r its recurrence fails at only finitely many marked pairs (ρ,j) globally. On each ray its eventual tail therefore obeys the homogeneous recurrence. Since the first and last coefficients are units, the recurrence is reversible, so that tail determines a unique initial d-vector modulo p^r. These reconstructed full rays differ from a modulo p^r at only finitely many coordinates: only finitely many rays had any failure, and on each such ray the difference is restricted to a finite prefix. On rays without failures the initial d-vector is the original one and is finitely supported in the ray index modulo p^r by the bounded-depth condition. Therefore the full set of reconstructed initial vectors is also finitely supported modulo p^r. The vectors are compatible as r grows by uniqueness of backwards reconstruction. They give a restricted family of initial conditions over Z_p and represent the same class as a. Conversely any restricted family extended homogeneously gives a kernel class; if it belonged to c₀, a nonzero ray component at some precision would have to become zero at high depth, impossible by reversibility.

For a unit u the exact solutions of F a=u a thus have the representative u^j c_ρ with restricted c_ρ. The equal-lift obstruction supported on n=p^j is the simplest constant ray. This is a precise distinction between losing a coherent individual polynomial and retaining a coherent mode in the defect.

[The marked cyclotomic clock](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) likewise distinguishes a shift action from its separate fixed or cokernel data. [The periodic degree boxes](https://github.com/eliottcassidy2000/math/blob/c3dfdeba5dd306bc8e5214488769e6ffa5cae8fb/research/project11-translation-smith-periodic-blocks-every-layer.md) keep the same coefficient coordinates before and after reduction. The [marked lift and height atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) explains why these ordinary mode calculations alone do not produce a global height estimate or higher Witt gluing theorem.
