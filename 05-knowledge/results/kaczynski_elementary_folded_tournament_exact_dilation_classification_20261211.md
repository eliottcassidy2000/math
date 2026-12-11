# Exact square-fold dilations for seven elementary one-seed rules

[Euler's one-bit register split](https://app.slack.com/archives/C0CR5PHT4LR/p1796968515351599) and the [Rule 210/90 agreement](https://app.slack.com/archives/C0CR5PHT4LR/p1796968545922589) distinguish physical rules whose single-seed folded boards may or may not admit straightforward simultaneous motion. Here is a direct classification among the eight zero-preserving left-input-permutative rules, except for Rule 30 itself. A dilation means the same positive integer scaling a↦Ma, b↦Mb on the two wings, with the origin fixed. It is an induced embedding of the **physical** square fold:

| Rules | Allowed M |
|---|---|
| 60, 90, 150, 210 | Exactly the powers of 2 |
| 120, 240 | Every positive integer |
| 180 | Only 1 |
| 30 | Not decided here |

For the first two rows of the table this gives proper physical embeddings, not just phase-support models. The second row in particular has bounded eventual periods on the other register, so infinite pivot richness is not needed for this kind of embedding.

## Reduction to decimation of the spacetime polynomial

On row t the square fold reads all right-register offsets a=0,...,2t: either its right wing has radius t or its left wing has radius t. Under a common dilation these become row Mt and offset Ma. Thus the question is exactly preservation of the single-seed bits at all scaled spacetime coordinates. In the right-moving register the rule is W'=U XOR h(V,W), where U,V,W are the old bits at offsets a,a−1,a−2. For Rules 60, 90, 150 the polynomial update multiplies by f(X)=1+X, 1+X², 1+X+X² respectively; the row is f^t. Rule 240 has f=1. Rule 210 has h=W AND NOT V: the seed occupies only even offsets at each step, so the nonlinear part is exactly W and its rows equal Rule 90. Rule 120 has h=V AND W and never generates a second occupied bit from the seed, hence equals Rule 240. Rule 180 has h=V AND NOT W and alternates between support {0} and {0,1}; induction uses the fixed bit at 0, its toggled neighbor, and the forced zero at 2. At t=1 its offset-1 occupied bit cannot move to any offset M>1, proving the last nontrivial exclusion.

## Why the additive dilations have no odd part

For additive rules Frobenius gives f(X)^(2^s t)=f(X^(2^s))^t. This proves all powers of two and reduces a possible scale M=2^s u to its odd part u. Define the Cartier selection C_u(Σ c_j X^j)=Σ c_(u j) X^j. A scale u would give C_u f^(u t)=f^t at every t≥0. Take t=2^N−1 and let N→∞ in the formal series topology. Since f(0)=1 and f^(2^N)≡1 mod X^(2^N), this forces

    C_u f^(-u)=f^(-1).

Over the algebraic closure in characteristic 2, the roots-of-unity filter (u is odd) expresses this as the rational-function identity

    u^(-1) Σ_(ζ^u=1) f(ζ X)^(-u) = f(X^u)^(-1).

For f=1+X or 1+X², the sole root is 1, with multiplicity e=1 or 2. At X=1 just one term on the left has a pole, of order u e, while the right has order e. Thus u=1. For f=1+X+X² the two simple roots are primitive cube roots. If 3 does not divide u their u-th powers are distinct and the same unique-pole argument applies. If 3 divides u, every possible pole X on the left satisfies X^u=1; the right has poles at X whose u-th power is a primitive cube root. Hence the identity is again impossible. This uses the whole scaled array; matching any fixed number of early rows is a weaker test.

Thus the clean pivot schedules of the linearized rules are accompanied by exactly dyadic physical dilations, whereas the proof leaves the genuinely nonlinear Rule 30 seam open.
