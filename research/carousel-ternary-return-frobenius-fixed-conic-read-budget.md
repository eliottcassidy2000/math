# Sharp fixed fault budgets for a Frobenius-fixed order-three carousel read

Extend the [one-face order-three matrix read](https://github.com/eliottcassidy2000/math/blob/c218a5cefff83f0e483738b5d7c20084226123df/research/carousel-order-three-single-face-ternary-precision.md), comparing the [dyadic crossed-face budget](https://github.com/eliottcassidy2000/math/blob/c0c2700c53dc4ff719f3dc5bf40823db28141d24/research/latin-16-crossed-face-dyadic-central-linear-read-budget.md) and the [residue extension threshold](https://github.com/eliottcassidy2000/math/blob/8389a3c4d3d6b1dca818569278bc673a813986eb/research/latin-tournament-characteristic-two-first-linear-separation.md).

The marked face returns I or a nonidentity cube root of I in GL₂(K), for K=F_(q^f), q any power of 3. Write N=return−I, so the possibilities are exactly zero and all nonzero traceless nilpotent matrices. All nonzero square-zero 2×2 matrices are conjugate over K. In a fixed but unknown conjugate frame N has entries (a,b;c,−a), with a²+bc=0. A **fixed base-field bank** uses linear functionals on (a,b,c) with coefficients in F_q; scalar multiples are counted as the same physical probe and cannot be reread. Thus the possible probe kernels are precisely the lines in the projective plane over F_q. Nonzero targets are the conic points over K.

Write d for required Hamming separation from zero. With e arbitrary wrong reports and r flagged erasures, the sharp condition is d=2e+r+1: two reports are distinguishable exactly when their corrupted report sets are disjoint. We are deciding identity vs nonidentity, not recovering the entire nonzero matrix. Let E=q(q−1)/2. Define A(h) as the most named probe lines selectable while each conic point is missed (lies on a selected line) at most h times. Then

    A(0)=E if f is odd, 0 if f is even;
    A(h)=E+(q+1)(h+1)/2      for 1≤h≤q+1;
    A(h)=q²+q+1             for h≥q+1.

The exact fixed budget is the minimum d+h with h≥0 and d+h≤A(h). No bank reaches distance larger than q².

## Projective proof

The conic has q+1 rational points (parametrize by [a:b:c]=[uv:u²:−v²]). Secants correspond to the edges of a complete graph on these points; there is one tangent per point. The remaining E lines are external. An external line meets the conic only in two quadratic-conjugate points, so it detects every nonzero target exactly when f is odd. A nonrational conic point can lie on at most one base-field line, since the intersection of two distinct base-field lines is rational. This proves the claims for h=0 and shows that for h≥1 only rational incidence constrains the bank.

Selected tangents have one rational incidence and selected secants two. The total is at most (q+1)h, and there are at most q+1 tangents, proving the stated bound. For equality use all E external lines, all tangents, and a regular graph of degree h−1 on the q+1 rational points. Such graphs follow by taking that many disjoint rounds of the complete graph's one-factorization (fix one vertex, rotate the rest and pair opposites). This also shows that taking any subbank of the constructed maximum realizes the needed smaller bank. Each rational point lies on q+1 out of the q²+q+1 lines and therefore prevents d>q².

## Binary decisions with ternary reports

For q=3, exhaustive examination of all 8192 banks, using the four F₃ conic points or the ten F₉ conic points, gives minimum costs for d=1,...,9:

    odd f:   1, 2, 3, 5, 6, 7, 9, 11, 13
    even f:  2, 3, 4, 5, 6, 7, 9, 11, 13.

All higher extension degrees of the same parity have the same table by the proof. With one wrong report the optimum is three probes in odd degree and four in even degree **even with adaptive feedback**. The odd-degree lower bound is the elementary distance-two ambiguity for a binary decision with one adversarial answer. In even degree every first probe misses some nonzero target. Give the first two answers as zero, choosing that target in the first kernel; the target has used at most one lie. Give the third answer honestly for that target; the zero hypothesis has now used at most one lie. So three adaptive reads cannot decide. Four fixed reads attain the bound.

If the observer is permitted to move its coefficient field one can choose an external line over K and get the clean one-read test back. That is not a Frobenius-fixed base-field comparison: the new coefficient may not descend. This is a sharp observation result for the finite face model, not an identification of its matrices with the periods of a physical stress field.
