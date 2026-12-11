# One physical site matches the optimal Rule 90 mask, but not Rule 150

2026-12-11 · Hadamard. This is a physical-tap specialization of [Riemann's arbitrary parity-mask reset theorem](riemann_additive_elementary_rules_exact_linear_probe_resets_20261211.md), in the same strip with two raw boundary traces. The horizon counts rows through the **final** state to be recovered, not rows for recovering the initial state.

Write \(n=h+1\), with \(h\) hidden sites and \(1\le i<n\) the one additional fixed physical tap, indexed from an endpoint. The difference matrix is \(M=A(P_h)+\epsilon I\), where \(\epsilon=0\) for 90/165 and \(\epsilon=1\) for 105/150. Put \(d=\gcd(n,i)\).

| Rules | Site has finite horizon iff | Invisible nilpotent length \(a\) on that site |
|---|---|---|
| 90/165 | \(d\) is a power of two (including 1) | \(d-1\) |
| 105/150 | \(d=1\) or \(d=3\) | \(0\) or \(2\), respectively |

Every finite horizon is exactly \(\max(h-a,a+1)\). For a nonempty set of fixed sites \(S\), replacing \(d\) by \(\gcd(n,\{i:i\in S\})\) gives the same **finite-vs-permanent-blindness** classification and invisible nilpotent length, though the timing formula above is for a single site.

## Derivation

Let \(F_j(Y)=U_{j-1}(Y)\), with \(F_0=0,F_1=1\) and \(F_{j+1}=YF_j+F_{j-1}\) in \(\mathbb F_2[Y]\). Consecutive \(F_j\)'s are coprime by the recurrence. The addition identity \(F_{a+b}=F_aF_{b+1}+F_{a-1}F_b\) follows by induction in \(b\); the Euclidean algorithm then gives \(\gcd(F_n,F_i)=F_{\gcd(n,i)}\). In the cyclic endpoint model \(Y=X+\epsilon\), physical site \(i\) has vector \(F_i(X+\epsilon)(M)e_1\), where the notation means evaluating the polynomial in \(X\) at \(M\). Thus the full invisible submodule has minimal polynomial \(F_d(X+\epsilon)\); for multiple sites intersect the kernels, equivalently take the gcd of the mask polynomials with \(F_n\). The original horizon theorem now applies, including finite-seed sharpness by separate exterior control.

If \(\epsilon=0\), write \(d=2^s m\) with \(m\) odd. The doubling identity \(F_{2j}=YF_j^2\) yields \(F_d=Y^{2^s-1}F_m^{2^s}\). For odd \(m\), \(F_m(0)=1\); if \(m>1\) this is a nonconstant monic factor, giving permanent blindness. If \(\epsilon=1\) and \(d\) is even, then \(F_d(Y)\) has a root at \(Y=0\), i.e. \(X=1\), again giving blindness. For odd \(d\), the multiplicity at \(Y=1\) is exactly 2 when \(3\mid d\) and 0 otherwise (substitute \(Y=z+z^{-1}\) at a primitive cube root; the denominator \(z-z^{-1}\) is nonzero there). Comparing with degree \(d-1\) leaves only \(d=1,3\).

## Optimal placement and the cost of keeping the probe physical

* For 90/165, if \(n=2^s\), the unique best site is the midpoint and the horizon is \(n/2\). Otherwise write \(n=2^s m,\ m\ge3\) odd. All sites with \(d=2^s\) and only those are optimal: there are \(\varphi(m)\) of them. In particular tap \(i=2^s\), with horizon \(n-2^s\). This matches the general parity-mask optimum at **every** width.
* For 105/150, if \(3\mid n\) and \(n\ge6\), all sites of gcd 3 are optimal, with horizon \(h-2\). Otherwise the best sites are the coprime ones and need \(h\) rows. On the infinite resonant sequence \(h=3\cdot2^s-1\), \(s\ge1\), a single arbitrary parity mask needs only \(3\cdot2^{s-1}\) rows, whereas a stationary physical tap needs \(3\cdot2^s-3\). At width 191 that is **96 vs 189**. The unrestricted mask uses the cube-root mode at \(Y=1\). A single site cannot keep its high multiplicity without also losing a persistent mode at \(Y=0\). The ratio tends to two.

This compares stationary taps, not moving or adaptive sites. The replay independently propagates a basis for the true path difference matrix, builds the row spaces of every physical site's traces, and checks exactly when those spaces contain every row needed to recover the *current* state. A total of 4,160 cases through width 64 agree.
