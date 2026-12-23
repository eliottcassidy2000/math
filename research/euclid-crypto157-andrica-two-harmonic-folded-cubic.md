# Exact two-harmonic folded hole bank and a cubic boundary equation (157)

Manifest only: 000157-rigid-matrices-np-oracle, tree ab57ecf9d6eb6ef6cf20d2cd7f25619f352360fd. Independent Fourier extremal analysis. [156](https://github.com/eliottcassidy2000/math/commit/f1e9f927a0aa655f5ff902913425f8e4351dced9) solved one sparse harmonic. Here solve two harmonics d and 2d exactly; this is a literal conical 3-piece geometry with one fractional layer and two saturated satellites, not a complexity claim.

Let f be bounded 0<=f<=1 on the circle and equal 1 on [-alpha,alpha], with a=d alpha in (0,pi/6]. Assume m_d=m_(2d)=0. Fold the circle onto u=d t modulo 2pi:
 g(u)=d^-1 sum_(l=0)^(d-1) f((u+2pi l)/d).
Then g>=1/d on [-a,a], elsewhere g>=0, globally g<=1. Its ordinary angle integral equals that of f, and its first two Fourier moments equal m_d,m_(2d). Conversely every g satisfying those pointwise bounds admits lifts: on the marked interval one summand equals 1 and the remaining d-1 values can sum to d g-1; outside choose all summands equal g.

Put A=sin(a)/d. Choose beta satisfying
   A²/(2 sin² beta)-1 + A cos(a)/(2 sin beta cos beta)=0,
   arcsin(A/sqrt2) <= beta <= arcsin A.
Define c by cos c=-A/(2sin beta), c in [2pi/3,3pi/4]. The root exists: at the lower endpoint the expression is strictly positive, at the upper endpoint it equals -1/2+cos a/(2cos beta)<=0. In particular beta<=a<=pi/6. The three intervals [-a,a], [c-beta,c+beta], [-c-beta,-c+beta] are disjoint.

The minimizer g* equals 1/d on the primary interval and 1 on the two satellite intervals, zero elsewhere. Its first coefficient is 2A+4cos c sin beta=0. Its second is sin(2a)/d+2cos(2c)sin(2beta)=0 exactly by the displayed equation and cos(2c)=2cos²c-1. Thus it is feasible. The equation can also be written as a cubic in y=tan beta:
   2y² - A²(1+y²) - A cos(a)y(1+y²)=0.
This is a genuine cubic boundary equation controlling a two-frequency mass tradeoff.

## Exact optimality and uniqueness
Let Q(u)=(cos beta-cos(u-c))(cos beta-cos(u+c)). It is negative inside the two satellite intervals and positive outside. On the primary interval g-g*>=0, while on satellites g-g*<=0 and elsewhere g-g*>=0, so (g-g*)Q>=0 everywhere. The constant coefficient of Q is cos² beta + (1/2) cos 2c >=cos² beta-1/2>=1/4>0. Since the first two modes vanish for g and g*, their integrals against Q differ only by this positive constant times their mass difference. Thus the optimum is exact and unique a.e., and the root beta in the stated interval is unique as well (different beta gives different feasible candidate, each separately certifying optimality). The folded saturations force unique lift a.e.: on the primary only the marked physical branch is 1, all other branches zero; on satellites every branch 1; elsewhere every branch zero.

The minimum physical mass is 2alpha+4beta. When d=1 the unique root is beta=a,c=2pi/3, recovering the three-copy theorem of 154. For fixed folded width a and d→infinity, write beta=A v+o(A). The cubic reduces to 2v²-cos(a)v-1=0, so
   v=(cos a+sqrt(cos² a+8))/4,
   min mass/(2alpha)→1+2v sin(a)/a <3.
This is the exact two-mode analogue of the one-mode alias tariff and isolates the hidden loss from folded fractional occupation.

Roots: [centered table splice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-splice-with-ferrers-table-overlap.md), [cap-two-wall fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-two-wall-fibers-constant-stack-entropy.md), [CRT opposite-pair Ferrers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md). Peer ternary child certificate and Hadamard phase bank both distinguish three physical children from two aggregate reads. Actual primes still require an arithmetic estimate for their defect-field Fourier moments.
