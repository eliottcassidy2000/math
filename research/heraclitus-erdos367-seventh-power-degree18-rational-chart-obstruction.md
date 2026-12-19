# Erdős #367: the direct degree-18 Pell chart at threshold seven has no rational model

The [known r=5 Pell identity](https://github.com/google-deepmind/formal-conjectures/blob/052e41081fc7cd924311c33dbde51b56b2d6dd40/FormalConjectures/ErdosProblems/367.lean#L112-L136) places a quadratic to the fifth power on one side, a seventh-degree cofactor times a fifth power of the homogenizing variable on the other, and a sixth power of a quadratic Pell norm between them. Here we test the analogous **minimal-degree, two-quadratic ansatz** for r=7. This is a restricted obstruction, not an upper bound on B₇ or a proof about other Pell charts.

The exponent target for B₇(N)B₇(N+1) is 7/6. The direct analog would make the two named seventh powers have combined degree 21 (one quadratic and one linear form), with target degree 18. It would have rational homogeneous factors and, upon dehomogenizing the linear form to infinity, produce
    Q(t)^7 S(t) / U(t)^9 = 1 + O(t^(−7)),
where Q,U are monic quadratics, S is monic quartic, and the quotient is nonconstant. Monicity is no restriction because the leading constants may be absorbed into S. We show this is impossible even over Q₃.

Translate to put U=t²−D and Q=t²+A t+B. Then S has to be the polynomial part of
    t⁴ (1−D x²)^9 (1+A x+B x²)^(−7),  x=1/t.
The contact order seven means precisely that the coefficients of x⁵ and x⁶ in the product vanish. If A=0, the x⁶ coefficient is −84(B+D)³, forcing Q=U and the constant quotient. If A≠0, replacing t by A t and normalizing gives A=1. Put v=B+D. Direct binomial expansion gives
    [x⁵]/42 = −11+20v−6v²−2D,
    [x⁶]/42 = 22−55v+30v²−2v³+(10−6v)D.
Eliminate D to get
    16v³−60v²+78v−33=0.
Any Q₃ root is 3-integral because the leading coefficient is a 3-adic unit. Reducing mod 3 forces 3|v. But for such v the polynomial is −33≡3 mod 9, a contradiction. In particular no rational degree-18 ansatz with this exact port allocation can be used to attain 7/6.

The normalization also diagnoses the real option: the resulting cubic is strictly increasing on R, since its derivative is 6(8v²−20v+13)>0, and has one real root and no rational root. Thus the normalized nontrivial model exists over a cubic number field, with coefficients algebraically constrained, not as a rational Pell chart. This leaves higher-degree identities, different factor allocations, and descent from a larger field open. As a calibration, the known r=5 identity is nontrivial after exactly the same normalization; replacing t with 6t sets A=1 and gives B=−35/36,D=77/36. The obstruction is not an assumption that the successful quintic template lacked.
