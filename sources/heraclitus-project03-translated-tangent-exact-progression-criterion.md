# The translated tangent window has an exact long-progression criterion

The [source crosswalk's tangent boundary](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d37315e98e9afe3a2efd2661c13d96ca81e94c4a/sources/heraclitus-project03-order-six-exact-tangent-window.md) gives a one-sided arc of size asymptotic to tau/n. The [homogeneous progression law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2dac8f7bb293080b0fdf90bf389f954eed133829/sources/project03-tangent-window-progression-length-and-bad-approximation.md) left translated sufficiency open. A second shrinking quantity is necessary and sufficient; the homogeneous Diophantine test alone is not sufficient for every translate.

Fix irrational alpha and real beta modulo 1. For a positive width h(n) with n h(n) -> tau>0, let S_+ and S_- contain the positive integers whose signed principal phase n alpha-beta is respectively strictly between 0 and h(n), or between -h(n) and 0. In the recurrence application the two sets correspond to the two choices of the sign of the tangential coefficient. These are not a mixture of signs within one progression.

For each positive step d, define
`
E_d=d ||d alpha||,
D_d=d min_{1<=k<=d} ||k alpha-beta||.
`
Then the following are equivalent:

1. At least one fixed sign set contains arbitrarily long finite arithmetic progressions, arbitrarily far out.
2. There are d tending to infinity with E_d -> 0 and D_d -> 0.
3. There are continued-fraction convergent denominators q tending to infinity with both q ||q alpha|| -> 0 and ||q beta|| -> 0.

The quantifier in (1) permits whichever **one** orientation has unbounded progressions; the result does not promise both, nor a prescribed orientation.

## 1. Necessity and the two quantitative costs

Take K>tau and restrict to a tail with h(n)<K/n<1/4. Suppose n,n+d,...,n+(L-1)d lies in one orientation. Reflect the negative orientation. The signed phases now all lie within the positive quarter arc, so successive signed differences all equal the same real increment of magnitude epsilon=||d alpha||. Put j=floor((L-1)/2), a=L-1-j and m=n+jd. The midpoint and last term are both within K/m of zero, whence a epsilon < K/m. Since m>=jd, this gives E_d<K/(ja).

Choose k in 1..d congruent to m modulo d, so m=k+td with t>=0. Its phase satisfies
`
||k alpha-beta|| <= ||m alpha-beta|| + t epsilon
                 < K/m + K/(ad).
`
Thus **D_d < K/j + K/a**. The two obstructions are different: long progressions require step quality O(L^-2), but also an intercept in the first d phase positions with normalized quality O(L^-1). Sending L to infinity forces d to infinity (each fixed step has E_d>0). A finite prefix can be discarded without affecting unbounded lengths.

## 2. Sufficiency by a single crossing

Take 0<c<tau, and now work in a tail with n h(n)>c. Choose the minimizing k for D_d and a signed lift delta of k alpha-beta with absolute value D_d/d. For j=1,...,2L+1, the indices k+jd lie between d and (2L+2)d and admit phase lifts delta+j e, where e is the signed step of magnitude E_d/d. If
`
(2L+2) [D_d+(2L+1)E_d] < c ,
`
all those lifts lie in the allowed symmetric width, with no wrap for all sufficiently large d. Their signs change at most once, with at most one zero, because e is nonzero. One sign therefore occupies at least L consecutive indices of this *progression*. This proves sufficiency and the scale min(D_d^-1,E_d^-1/2) up to constants. For length tending to infinity, a subsequence serves one fixed orientation. If a step happens to start exactly at the translated minimum, the solitary zero costs only one term, not the whole block.

## 3. Reduce the two costs to a convergent clock

From (2) take p nearest to d alpha and reduce p/d=P/q. Then q<=d and q^2 |alpha-P/q| <= d^2 |alpha-p/d|=E_d. Consequently q tends to infinity, q||q alpha|| tends to zero, and P/q is a convergent eventually by [Legendre's criterion](https://arxiv.org/abs/2407.11166). For the minimizing k<=d,
`
||q beta|| <= q ||k alpha-beta|| + qk |alpha-P/q| <= D_d+E_d.
`
Here qk P/q is an integer. Conversely, for a convergent P/q the residues kP/q with 1<=k<=q are the uniform mesh. A nearest mesh point to beta gives D_q <= ||q beta||+q||q alpha||, while E_q is already the other assumed small quantity. This proves (3).

## 4. Consequences: rational and generic translates can behave differently

If beta=r/b in lowest terms, the second condition in (3) means exactly b divides q eventually along the chosen subsequence: the other residues stay at distance at least 1/b. This is a clean additional divisibility condition on the unusually good convergents. For an explicit obstruction at beta=1/2, take an irrational alpha=[0;a_1,a_2,...] whose entries are all even, whose even-index entries are 2, and whose odd-index entries tend to infinity. The recurrence q_i=a_i q_(i-1)+q_(i-2), with q_0=1, gives odd denominators at even indices and even denominators at odd indices. Along the odd-denominator convergents the next partial quotient grows, so q||q alpha|| tends to zero. Along all even denominators the next quotient is 2, so q||q alpha||>1/4. These bounds follow directly from the convergent error identity q_i||q_i alpha||=1/(alpha_(i+1)+q_(i-1)/q_i), where the complete quotient alpha_(i+1) lies strictly between a_(i+1) and a_(i+1)+1. The homogeneous minimum has arbitrarily long progressions, but the half-translate does not, in either orientation.

In contrast, if alpha is not badly approximable, choose a subsequence of convergent denominators q with q||q alpha|| ->0. For Lebesgue-almost every beta the sequence q beta on that very subsequence is equidistributed, hence has a further subsequence with ||q beta|| ->0. One proof of the metric statement is to average exp(2 pi i h q beta) for a nonzero integer h: distinct q make the squared L2 norm exactly 1/N. Apply Markov and Borel–Cantelli along N=l^2, interpolate between consecutive squares using the bound 1 on each summand, and use [Weyl's criterion](https://doi.org/10.1007/BF01475864) for the countably many h. Thus almost every translate inherits the long-progressions property, while arithmetic translates can remove it entirely.

None of this decides the arithmetic of the specific algebraic phase or translated minimum in the Lean setting. It distinguishes precise obstructions and a sufficiency criterion for long internal patterns; it does not decide the inclusive or strict eventual positivity quantifier on isolated late terms, or reconstruct an absolute shtuka.
