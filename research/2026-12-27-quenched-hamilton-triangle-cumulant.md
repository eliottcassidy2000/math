# Quenched signed triangle cumulant: 4/n on individual typical boards

Let T be a uniform labeled n-tournament, M=n(n-1)/2 actual arcs, and
P_1,P_2,P_3 independent uniform Hamilton paths of T. Conditional on T
write X_ab=|P_a intersect P_b|. Let h_e=Pr(e in P_1|T), let
M_{ef}=Pr(e,f in P_1|T) including M_{ee}=h_e, and let C=M-hh^t be
the actual arc-indicator covariance matrix (here M denotes the matrix
when subscripted, and the number of arcs otherwise).

**Exact identity, every tournament:**

    cum(X_12,X_13,X_23 | T) = tr(C^3)+3 h^t C^2 h >= 0.    (1)

**Asymptotic, in probability for uniform T or its H^2 tilt:**

    n cum(X_12,X_13,X_23|T) = 4+O_p(n^(-1/2)).
    cov(X_12,X_13|T) = O_p(n^(-3/2)).

In particular the first-order triangle cumulant is quenched, not a
mixture effect from H^3 weighting. We do not assert the entire signed
first-order joint PGF is quenched with deterministic coefficients.

Proof of (1): conditional independence of the three paths gives
a=E X_12=h^t h,
E X_12 X_13=h^t M h, and E X_12 X_13 X_23=tr(M^3).
Expand M=C+hh^t. Then h^t M h=a^2+h^t C h and
tr(M^3)=tr(C^3)+3h^t C^2h+3a h^t C h+a^3.
Subtract the three products of means and pair moments and add 2a^3
to obtain (1). C is positive semidefinite, proving the sign.
Also cov(X_12,X_13)=h^t C h exactly.

For the asymptotic use the collision floor from
[the quenched joint overlap proof](https://github.com/eliottcassidy2000/math/commit/2bcdd5dc4179681b43093002786099f67ccc7bb5).
Write m_k=C(n-1,k)/C(M,k), V_k=sum_{|B|=k}(h_B-m_k)^2.
That proof shows V_1,V_2=O_p(1/n) in both laws. Let delta=h-m_1*1,
so ||delta||^2=V_1, m_1=2/n and ||h||^2=O_p(1).
Since every path uses exactly n-1 arcs, C*1=0.

Split C=D+E into diagonal D (entries h_e(1-h_e)) and zero-diagonal E.
We have ||D||op<=max h_e<=m_1+sqrt(V_1)=O_p(n^-1/2).
For off-diagonal e,f, split

    E_ef = (h_{ef}-m_2)+(m_2-m_1^2)+(m_1^2-h_e h_f).

The squared Frobenius norm of the first term is 2V_2.
For the constant second term m_2-m_1^2=O(n^-3), its squared norm is
O(M^2 n^-6)=O(n^-2).
For the last term, even including its diagonal,

    ||hh^t-m_1^2 11^t||F
       <= ||delta|| (||h||+m_1||1||) = O_p(n^-1/2).

Hence ||E||F=O_p(n^-1/2), and ||C||op=O_p(n^-1/2).
C*1=0 now implies h^t C h<=||C||op V_1=O_p(n^-3/2) and
h^t C^2 h<=||C||op^2 V_1=O_p(n^-2).

The cubic trace is especially simple because E has zero diagonal:

    tr(C^3) = tr(D^3)+3 tr(D E^2)+tr(E^3).

The mixed term is bounded by ||D||op ||E||F^2=O_p(n^-3/2)
and |tr(E^3)|<=||E||op ||E||F^2=O_p(n^-3/2).
Finally tr(D^3)=sum h_e^3(1-h_e)^3. Cubic expansion around m_1 gives
sum h_e^3=M m_1^3+3m_1 V_1+O(V_1^(3/2))
=4/n+O_p(n^-3/2).
The difference to tr(D^3) is at most 3 sum h_e^4
<=3 max(h_e) sum h_e^3=O_p(n^-3/2). Substitute in (1).

This closes the question whether board-to-board first-order fluctuation
could destroy the third joint cumulant: its value scaled by n converges
to 4 in probability, even though first-order fluctuation of the
individual means 2(n-1)/n+V_1 is not determined by this proof.

Structural extension: define the centered bilinear kernel
g(P,Q)=sum_e (1_{e in P}-h_e)(1_{e in Q}-h_e).
For any cyclic sample-label graph of length k>=3, the expected product
of its g-edges conditional on T is exactly tr(C^k), by contraction at
each path. Thus the spectral object is the actual covariance matrix,
not the pairwise marginal overlap count. This identity alone does not
supply the leading constant for k>=4; the above Frobenius bound allows
spectral outliers at that scale.
