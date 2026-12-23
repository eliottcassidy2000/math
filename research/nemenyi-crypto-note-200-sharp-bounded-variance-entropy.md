# Sharp bounded likelihood variance versus logarithmic divergence

2026-12-23. Circular pass 19/223, [note 200](https://github.com/anthropics/crypto-notes/tree/main/notes/000200-adaptive-coin-flipping-bound). Read the README and mathematical scalar variance/logarithm inequality near the end of suspicion.tex. The following is a standalone probability moment theorem about positive mean-one variables; it does not construct or improve a protocol attack.

Let X take values in (0,b], with b>1 and E X=1. Put V=E(X−1)² and D=E[-ln X]=E[X−1−ln X]. Suppose V>0 (automatically V<b−1). Write a=1−V/(b−1)∈(0,1). Then the sharp tradeoff is

D >= ((b−1)(−ln a)+(1−a)(−ln b))/(b−a).

Equality iff X is the two-point distribution on {a,b} with mass (b−1)/(b−a) at a and (1−a)/(b−a) at b. In particular this is an exact nonlinear variance frontier, not merely a pointwise linear inequality.

Proof: for a fixed V, let Q be the unique quadratic polynomial with Q(a)=−ln a, Q'(a)=−1/a, Q(b)=−ln b. By the Hermite interpolation remainder, for any x∈(0,b] other than the interpolation nodes, f(x)-Q(x)=f'''(ξ)(x−a)²(x−b)/6, for f(x)=−ln x and some ξ between the nodes and x. Since f'''(ξ)=−2/ξ³<0 and x−b<=0, Q is a strict minorant off the two nodes. Its expectation depends only on E X=1 and E X²=1+V. The specified two-point law has these moments, so its expectation of Q equals D for that law and supplies the lower bound for every X. Equality follows from strictness. For V=0 the variable is constant 1 and D=0.

The optimal universal linear bound is
V <= C_b D, C_b=(b−1)²/(b−1−ln b).
For x>0 the ratio R(x)=(x−1)²/(x−1−ln x), extended continuously at x=1, is strictly increasing. Its derivative has sign of (x−1)(x−1/x−2ln x), which is positive away from 1 since the second factor has derivative (x−1)²/x² and vanishes at 1. Hence R(x)<=R(b); integration proves the upper bound. Sharpness under the mean-one constraint follows from the above two-point laws as a→1 from below (V→0). For b=e^δ this gives C_b=(e^δ−1)²/(e^δ−1−δ)=2+(4/3)δ+O(δ²), instead of the coarser scalar factor 2e^δ in the source inequality. The nonlinear bound tightens as the variance moves away from zero. None of this changes the source's protocol theorem, which is not studied here.

## Three archive roots
- [Local Euler window residue phase](https://github.com/eliottcassidy2000/math/commit/9e3161b650d5271fc040b25d47f19b0a47ca32b3): the logarithmic coordinate must stay exact rather than be replaced by a quadratic too early.
- [Grounded finite trace tree entropy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/grounded-finite-trace-log-degree-tree-entropy.md): a small set of actual moment constraints supports an exact convex extremum.
- [Armstrong weighted valuation simplex](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/armstrong-inert-erasure-weighted-valuation-simplex.md): the extremal mass lives on a named two-site support, not an assumed Gaussian distribution.
The Hermite minorant gives the scalar counterpart of jointly feasible named-support arguments used in the current discussion.
