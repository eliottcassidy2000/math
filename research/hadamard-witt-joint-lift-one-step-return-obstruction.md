# The exact one-step obstruction after ordinary marked gluing

Start with the [joint subgroup/quotient criterion](https://github.com/eliottcassidy2000/math/blob/47a7b596efdb2b4af52d7db63c47eaf3ff69d8fa/research/hadamard-witt-simultaneous-subgroup-quotient-lift-receipt.md) for finite abelian p-group extensions H_i↪G_i↠Q_i. Add automorphisms F_i of G_i preserving H_i. Assume the fixed H and Q maps intertwine the induced actions and an ordinary joint lift L exists.

Put K=Hom(Q_1,H_2), viewed as maps G_1→G_2 by factoring through Q_1 and H_2. Set U(k)=F_(H_2) k F_(Q_1)^(-1) and δ=F_2 L F_1^(-1)−L, which is in K. A joint lift commuting with the actions exists exactly when [δ]=0 in K/(U−1)K; if so there are exactly |ker(U−1)| of them. Indeed changing L to L+k changes its defect by (U−1)k.

If F_1^f=F_2^f=1, the norm (1+U+…+U^(f−1))δ vanishes by telescoping. For p not dividing f, averaging the f translates of L always gives an invariant lift. If p divides f, the class can survive even for split ordinary extensions: take odd p, G_i=F_p², H the first line, F_i=[[1,1],[0,1]], identity on H and negation on Q. The two induced actions are identity, so U=1. Every joint lift has matrix [[1,c],[0,−1]] and defect [[0,−2],[0,0]], nonzero in K. Thus an ordinary joint lift and a full return of length p do not certify a one-step comparison.

Scope: finite additive marked returns, not existence of an absolute Frobenius action or cross-prime gluing.
