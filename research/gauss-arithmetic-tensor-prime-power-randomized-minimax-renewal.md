# Randomized minimax on every prime-power clock is an exact renewal law

Extend [Euler's prime-square result](https://github.com/eliottcassidy2000/math/blob/ef3b7f8e8864bf1c1e3f36b34994fe1cb71599ba/research/arithmetic-tensor-prime-square-randomized-minimax.md). For an odd prime p, a clock C_(p^k), and integral mass m≥3, let t=m−1 and define the primitive-order costs

    c_j = log(t+1) − log[(t^(p^j)+1)/(t^(p^(j−1))+1)] / phi(p^j)    (j≥1).

They decrease strictly to c_inf=log(1+1/t)>0 by the integral formula in Euler's note. Define a_0=1 and, for l≥1, the positive renewal recurrence

    a_l = sum_(r=1..l) [(c_r−c_(r+1))/c_1] a_(l−r).

Then the unique optimal unit-symmetrized distribution of one-outlier separations gives order p^(k−l) probability a_l/S_k, where S_k=sum_(l=0..k−1) a_l. Every order gets positive mass. Its exact worst expected cost is

    M_k = c_1/S_k.

Under the [all-mass scalar one-outlier theorem](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/research/arithmetic-tensor-fourier-leakage-exact-one-outlier-threshold.md), this is also the value against the full randomized split class by finite minimax. Uniqueness here only concerns the symmetrized order weights among one-outlier distributions, not arbitrary optimal mixtures of tapes.

## Matching primal and dual

Index rows by the order p^i of the frequency character and columns by the order p^j of the separation. Conditional unit averaging gives the symmetric cost matrix A_ij=c_(i+j−k) if i+j>k and zero otherwise. Indeed evaluating random order-p^j separations at an order-p^i frequency gives uniform primitive roots of order p^(i+j−k) when the exponent is positive, and the trivial value otherwise.

The equations saying all rows have identical cost are

    c_1 a_l + c_2 a_(l−1) + ... + c_(l+1) a_0 = c_1.

Their successive differences give the announced positive recurrence. Thus the proposed probability vector w satisfies A w=M_k 1. By symmetry, the same w on the frequency player gives w^T A=M_k 1^T. It certifies the lower bound and proves optimality. Since every dual weight is positive, any optimal primal vector must equalize every row; the matrix is antitriangular with nonzero antidiagonal, so that vector is unique. At k=2 this immediately recovers Euler's mixing weights.

At mass two all c_j=log 2, the highest-order row pays log 2 for every order, and every distribution is optimal. The strict all-order mixture starts at mass three.

## Limit at fixed p and m

The renewal kernel b_r=(c_r−c_(r+1))/c_1 is positive with sum 1−c_inf/c_1<1, so sum a_l=c_1/c_inf. In particular M_k decreases to c_inf, and the limiting distribution of the number of missing p-adic levels is a_l c_inf/c_1. It has generating function (c_inf/c_1)/(1−B(z)), where B(z)=sum_(r≥1) b_r z^r. The kernel terms decay faster than any geometric progression by the explicit formula for c_j. Hence there is a unique positive R>1 with B(R)=1, and the positivity of every b_r excludes any other pole on |z|=R. The simple pole gives the sharper asymptotic

    M_k−c_inf ~ [c_inf^2 / (c_1 (R−1) B'(R))] R^(−k).

Here the exact norm fibers, not a uniform-random choice of distances, select the mixture. This is a formal expected budget, not a deterministic arithmetic lift or a statement about actual prime gaps.
