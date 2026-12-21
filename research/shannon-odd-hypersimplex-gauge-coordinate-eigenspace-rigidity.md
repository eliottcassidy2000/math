# Higher odd hypersimplices: a rigid coordinate-gauge eigenspace

Follow [Lagrange's folded-distance recovery](lagrange-hypersimplex-triangle-bias-reconstructs-folded-distance.md) and [the two Petersen simplex frames](shannon-petersen-regular-gauge-twelve-simplex-frames-rook-read-budget.md). This proves a different assertion from automorphism-group recovery: exactly which switching gauges give the coordinate row sum, in every odd half-weight.

Let m>=3 be odd, and K(A,B)=(-1)^|A∩B| on all m-subsets of [2m], including its diagonal. Complement changes every row or column sign. Select one representative per complementary pair and set S_{AB}=(-1)^|A∩B| for distinct representatives, S_{AA}=0. On complement-antisymmetric functions K is twice the representative matrix with its original diagonal -1; thus S=1+K/2 there, in the sense of operators.

## An exact spectral ladder

Let U_j be the span of containment indicators f_J(A)=1[J⊆A], |J|=j. These spaces nest up to U_m, all functions, since smaller containment indicators are sums of larger ones with a constant multiplicity. K f_J depends only on r=|A∩J|:
K f_J(A)=[t^(m-j)] (-1)^r (1-t)^(m-r)(1+t)^(m-j+r).
Expanding in binom(r,k), each term is in U_k. The top coefficient, the jth finite difference, is
(-2)^j [t^(m-j)](1-t²)^(m-j).
Indeed the finite difference applied to the geometric ratio -(1+t)/(1-t) multiplies its r=0 term by (-2/(1-t))^j. Since K is symmetric, each orthogonal difference U_j⊖U_{j-1} is an eigenspace with this coefficient. Complement acts there by (-1)^j: f_J(A^c)=prod_{i∈J}(1-1[i∈A]) mod lower degree. Restrict to odd j. The exact eigenvalues of S on each nonzero odd layer are
lambda_j = 1 + (-2)^j (-1)^((m-j)/2) binom(m-j,(m-j)/2)/2.
For successive odd j the magnitude of lambda_j-1 increases by (m-j)/(m-j-1)>1. The eigenvalues are therefore all distinct, including for m=3 where they are +3,-3; for m=5 they are -5,+9,-15. All layers needed for this separation follow from the finite-dimensional nesting; no assumption of an irreducible representation is needed.

## Every regular gauge with coordinate row sum comes from a coordinate

For a diagonal sign gauge D=diag(d), row sum c of D S D is equivalent to S d=c d. Hidden-coordinate gauges produce eigenvectors in U_1⊖U_0: their antisymmetric extension is ±(2 1[i∈A]-1). By spectral separation, any +/-1 vector with the same eigenvalue lambda_1 has an antisymmetric extension f(A)=sum_{i∈A}a_i, sum a_i=0. Comparing two sets differing by the exchange i↔j gives a_i-a_j in {-2,0,2}. Thus a_i take exactly two values separated by 2 (constant cannot give +/-1). If s coefficients have the upper value, possible numbers chosen from those s over m-subsets fill an integer interval of length min(s,2m-s). To take only two values requires s=1 or 2m-1. Hence f is exactly +/- the membership character of one coordinate. There are precisely 2m projective gauges of that row sum.

This generalizes the six hidden-coordinate gauges of Petersen, and separates them from the extra six outer gauges. At higher odd m a coordinate-eigenvalue test already singles out the coordinate gauge without knowing the hidden coordinate. It does not classify all Boolean eigenvectors of the other Johnson layers and does not claim an even-m representative-choice theorem (there complement no longer flips the signs).

## Further transfer

The fixed total linear and cubic moments in [27/125 local density](shannon-27-125-central-cubic-three-five-density-contrast.md) separate ranks by arity. Here the binomial difference ladder is the exact spectral counterpart of a Pascal/Gilbreath filter, but antisymmetric and symmetric sectors have different admissible information. The [even A000568 formal series](shannon-a000568-even-bit-formal-transcendence-pascal-invariance.md) illustrates a distinct kind of closure under Pascal operators; unlike this finite filtration it is not a finite automatic signal. For gluing across the tournament matrix charts, keep the row-sum eigenvalue as a typed register rather than only the signed triangle histogram.