# Two ticks short of the all-cut Nyquist notch: the majority dual is exact

In the [r-port all-cut grid register](https://github.com/eliottcassidy2000/math/blob/307d23d49c5e7ba9da21fa409b9eae15a97da47f/research/artin-all-cut-nyquist-grid-threshold-and-one-tick-deficit.md), perfect cancellation starts at r−1 ticks. At T=r−3, r≥3, the exact minimum worst magnitude across nonempty proper cuts is

    1 / (2^(r−1−2n) binom(2n,n) − 1),   n=floor(r/2).

At six ports this gives 1/9 at three ticks, versus 1/5 if the singleton notches must be exact at that horizon; compare the [Petersen dual clock](https://github.com/eliottcassidy2000/math/blob/6312b8f01b82bba22b6d6804858ad7fb47de4d03/research/six-port-minimum-pair-clock-projective-plane-triple-obstruction.md). Thus the named singleton can deliberately retain leakage to make the worst proper cut smaller. At four ports the answer at one tick is 1/2.

## Lower bound

Complement each tick-parity mask. The new mask b lies on the odd affine hyperplane H of m=2^(r−1) points, with exactly its r unit vectors e_i missing. Every other odd mask lifts to a permitted allocation. Complementation only changes signs of report values, not magnitudes. Use one representative S from each complementary pair of subset characters, keeping S=empty for the trivial. Put a=E[sgn(∑ X_i)X_1] for independent fair signs X_i, using sgn(0)=0. Summing the r zero probabilities at the absent points via Fourier inversion gives

    0 = r + ∑_(S≠empty) (r−2|S|)·Eχ_S(b).

The sum of the absolute weights in the nontrivial sum is m E|∑ X_i|−r = r(ma−1). Hence the claimed lower bound is 1/(ma−1), since a=binom(2n,n)/4^n.

## Attainment and its positive lift

For any odd k define a_k=E[sgn(∑ X_i)X_1⋯X_k]. At odd k=2j+1,

    a_k/a = (−1)^j binom(n,j)/binom(2n,2j).

To see it, take the discrete derivative in the first sign. If r is odd it is the indicator that the other 2n signs balance. If r is even it is half the indicator that the other 2n−1 signs sum to ±1, whose conditional distribution is the marginal of the balanced 2n-sign slice. The factor from taking the expectation of the derivative is a, equal to the displayed central-binomial probability in both cases. On the balanced slice, exchangeability gives the moment ratio by reading coefficients of (1+z)^n(1−z)^n=(1−z²)^n. In particular a_k≤a.

Take the nontrivial reports to be −sgn(r−2|S|)/(ma−1); this prescription respects the complement sign on H. Inversion gives at b of odd weight k the explicit probability

    p(b) = (a−a_k)/(ma−1).

Indeed the Walsh transform at b of the full majority sign is 2^r a_k, so its sum over subset representatives is m a_k. Thus all probabilities are nonnegative, the absent unit vectors get zero, and normalization is automatic from the constant coefficient 1. If r is odd there are no zero dual weights, so equality in the lower bound fixes every report and this parity law is unique. For even r the prescription gives an optimizer but this argument makes no uniqueness claim.

At six ports, the complemented mask has weight three with total probability 5/6 and weight five with probability 1/6, uniformly within layers. In actual parity it has weight three or one. The singular weight-one layer can physically lift by putting the two spare ticks at a zero position. This preserves every cut sign. The symmetric law then has singleton report +1/9 and pair report −1/9, while the half-set law suppresses singletons at the expense of larger pair leakage.

Replay: integer Walsh transforms on all Boolean masks for r=3,…,15 checked the coefficient formula and positivity. The first denominators of the optimum are 1, 2, 5, 9, 19, 34, 69, 125, 251, 461, 923, 1715, 3431. This is exact finite-grid readout, not the continuous all-cut or Artin divisor-location problem.

## Even-port optimizer dimension

[Kaczynski independently obtains the same minimax value](https://github.com/eliottcassidy2000/math/blob/966f79c0bf26986f5979f538e7eec7a881316d6d/research/artin-all-cut-nyquist-two-ticks-short-krawtchouk.md) using a partial Krawtchouk sum. The exact dimension of the even-port optimal parity polytope is

    (1/2) binom(r,r/2) − r + 1.

Only the balanced characters can vary, by equality in the dual bound. One from each complementary pair supplies B=binom(r,r/2)/2 variables. Preserving the unit-vector zero probabilities imposes the matrix whose column for S is the sign vector with −1 in S and +1 outside. These columns span the sum-zero subspace: allowing both complementary columns only adds negatives, and exchanging two positions in a half-set gives twice a coordinate difference. Hence the matrix has rank r−1. The majority optimizer sits in the relative interior: its balanced coefficients are zero (strictly inside the allowed interval), and for even r its only zero point masses are on the unit vectors. The latter follows from the balanced-slice ratio: for 1≤j≤n−1 there are strictly more 2j-subsets of a 2n-set than those which are unions of j specified pairs, so the ratio has modulus <1. Small perturbations in the kernel are therefore all feasible. Four ports have dimension zero, six have dimension five, and eight have dimension twenty-eight. This is a dimension of parity laws, not a claim that their physical lifts are unique.
