# Arbitrarily many directional shadows: primitive graded Smith transport and sparse parity depth

Combines [the exact three-shadow mixed-moment decoder](https://github.com/eliottcassidy2000/math/blob/14ac1021ef8743bc4a635f4a8d3ac669d2079fe3/research/gilbreath-three-shadow-exact-mixed-moment-bank-sparse-parity-depth.md) with [Euler's actual fourth-shadow collision](https://github.com/eliottcassidy2000/math/blob/b1083623c56eaea99160147c304e5532244dc7a1/research/euler-gilbreath-four-shadow-eight-site-trade.md). The result covers every finite list of distinct rational directions, with a primitive integral graded inverse, sharp total-degree cutoff, and a simple single-moment decoder whenever the directions have a common unit coefficient.

Let a k×l integral board have polynomial P(x,y). Retain row and column histograms and t additional linear shadows along primitive integer directions (u_i,v_i), both positive and gcd(u_i,v_i)=1, distinct up to scaling. The shadow P(z^{u_i},z^{v_i}) counts u_i a+v_i b. For convenience put a_i=v_i,b_i=u_i, so its kernel generator is y^{b_i}−x^{a_i} if parameter substitution x=z^{b_i},y=z^{a_i}. Equivalently choose the primitive relation directly, with any orientation of the two labels.

The integral kernel of all shadows is exactly
```
P=GQ,
G=(x−1)(y−1) ∏_(i=1)^t (y^{b_i}−x^{a_i}),
deg_x Q < K=k−1−Σ a_i,
deg_y Q < L=l−1−Σ b_i.
```
If either width is nonpositive the kernel is zero. The binomial is prime over Z because the parametrization to Z[z] has that principal kernel: along each equal exponent chain the difference of monomials is divisible by the primitive binomial. Distinct such binomials and the two axis factors are nonassociate primes, so their product divides. Degrees add separately in the domain, proving the translate basis and rank KL.

## 1. Fourth shadow: the explicit optimal triangular decoder

For the new a+2b shadow Euler's binomial is y−x². Set X=x−1,Y=y−1. Then
```
G=XY (X−Y) (Y−2X−X²)     (overall sign irrelevant).
```
The leading homogeneous part is H=XY(X−Y)(Y−2X). Its highest Y exponent is3 with coefficient −X. If Q(1+X,1+Y)=Σ q_uv X^uY^v, read exactly KL mixed moments M_(u+1,v+3) of P, 0≤u<K=k−4,0≤v<L=l−3.

Process by increasing total degree u+v, and within a degree by decreasing v. Contributions from the higher-degree part of G involve previously decoded lower-total-degree q. In the leading homogeneous multiplication the unit term −X Y³ multiplies exactly q_uv; every other term has lower Y exponent, hence involves q with the same total degree and higher v. These are already computed. Thus the decoder is integral triangular with unit diagonal at every degree, including mod2. It is minimal in number (rank KL) and reaches exactly K+L+2=k+l−5 as highest total degree, which is also necessary.

The first quartic moment for a single translated switch is M_(1,3)=−Σ Q_ab, agreeing with Euler's actual example. For arbitrary many switches this is just the first rung of a full exact inverse.

## 2. More directions with a common unit side

If every binomial has b_i=1 (after choosing common x,y axes), then the initial homogeneous part is
```
H=XY∏(Y−a_i X)
```
with unit coefficient on X Y^(t+1). The same moment positions M_(u+1,v+t+1) give the same grading-first, descending-v triangular decoder. It works uniformly for all characteristics including primes dividing some a_i. The required total degree is K+L+t (because the largest quotient degree is K+L−2 and G has order t+2). This attains the sharp total-degree bound, not just a possibly much larger degree based on the full nonlinear binomial generator.

The number of independent new bits/scalars per degree D is the number of u+v=D−(t+2) in the K×L quotient rectangle, a convolution of two intervals. This is an exact arithmetic Hilbert budget.

## 3. No common unit direction: still primitive graded Smith transport

For arbitrary primitive pairs (a_i,b_i), the initial homogeneous part is
```
H=XY∏(b_i Y−a_i X).
```
It is a primitive integral polynomial by Gauss's lemma. In each homogeneous quotient degree d, multiplication by H maps the allowed free module of q monomials (bounded K,L) into all homogeneous moments of degree d+t+2. It is injective and has **saturated integral image**: if an integral output lies in that image over Q, the corresponding rational quotient must have integral coefficients, by Gauss's lemma applied to primitive H and clearing denominators. Its exponent support is already fixed by the rational preimage, so the rectangle restriction introduces no extra divisibility condition. Equivalently every nonzero Smith factor is1.

Therefore there is an integral left inverse in each degree. Read rank-many integer linear combinations of the degree's binomial moments obtained from the Smith left inverse; subtract known higher-generator-degree terms from earlier quotient grades. This gives a minimal KL-scalar linear bank for the entire integral quotient. A single individual moment need not have a unit coefficient when both a_i,b_i exceed one, so the combination is important. The saturated map, not a chosen rational diagonalization, is the correct exact transport across every prime. The highest required total degree is always t+K+L, because a shifted quotient supported at its highest corner has order K+L−2 and forces that degree.

## 4. Sparse characteristic-two delay is invariant except for the number of shadows

In every characteristic each primitive factor has a nonzero degree-one initial part: a prime cannot divide both a_i and b_i. Thus ord_(1,1)(G)=t+2 even after reduction, and ord(GQ)=t+2+ord(Q).

For a trade register Q with at most s nonzero unshifted coefficients, the exact sparse-moment detection degree over F2 is consequently
```
t+2 + max{u+v: 0≤u<K,0≤v<L, popcount(u)+popcount(v)≤floor(log₂ s)}.
```
This uses the previously proved minimum-weight tensor induction (valid for arbitrary subsets of Pascal rows). The same sharp witness is (x−1)^u(y−1)^v; each new primitive shadow adds exactly one degree to the detection delay while decreasing the quotient rectangle by its direction lengths. Over characteristic zero the sparse bound is t+s+1 (sharp whenever one side is long enough), from the ordinary Vandermonde argument. Thus the added shadow exchanges a reduction of hidden rank for a predictable increase in the vanishing order. It does not merely add another redundant histogram.

Historical dictionary: this is the marked integral gluing across the arithmetic tensor, with primitive homogeneous Smith cuts rather than rational scalar reads; the Mac Lane overlap perspective appears as reconstruction by ordered quotient grades, and the prior 1/8 wedge/fourth-power fractal is the tensor popcount cutoff over F2. The actual fourth-shadow prime witness demonstrates that the new factor does not remove every target ambiguity. The remaining hidden register is described exactly; no prime-wall bound or absolute-shtuka existence claim is made.
