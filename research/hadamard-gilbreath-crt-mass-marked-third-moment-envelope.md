# A marked tail mass couples the two CRT reads at third order

The [individual-cap envelope](https://github.com/eliottcassidy2000/math/blob/060601062ade6b368f494bcb91783f551dee618f/research/euler-gilbreath-crt-cap-aware-common-tail.md) fixes R but forgets tail mass. Retain m=Σx including any diffuse mass and a per-slot bound h<1/4. Write A=−log R−m and B=−log H+5log R+2m. Then A is quadratic in the weights and B is cubic. In particular the following joint bounds improve the admissible region when prefix comparisons also constrain m:

    m E(F^(-1)(A/m)) ≤ B ≤ A E(h)/F(h),

where F(0)=E(0)=0, and for x>0

    F(x) = [−log((1−2x)/(1−x))−x]/x,
    E(x) = [−log((1−4x)/(1−x))+5log((1−2x)/(1−x))+2x]/x.

The m=0 tail is the identity. These are rigorous bounds for all finite or summable tails, hence for prime tails, even when the exact mass is known only by an interval. They are sharp in the enlarged moment class in which the distribution of slot size under mass sampling is arbitrary. That enlargement is not a claim about an arbitrary rational count of prime slots.

## Why the coefficient five is forced

Using c_j=(2^j−1)/j,

    F(x)=Σ_(j≥2) c_j x^(j−1),
    E(x)=Σ_(j≥2) c_j(2^j−4)x^(j−1).

Indeed (4^j−5·2^j+4)=(2^j−1)(2^j−4). Thus the fixed mass removes the linear term, and the coefficient five removes exactly the quadratic part of the H-read. This exposes the cubic statistic instead of absorbing it into a quadratic error.

Choose a slot with probability x/m, and assign diffuse mass to size zero. The mean values of F and E under that law are A/m and B/m. The function E∘F^(-1) is strictly convex on F([0,h]): its slope E′(x)/F′(x) is increasing in x. To see this, the ratio is the weighted average of the strictly increasing numbers 2^j−4 with weights (j−1)c_j x^(j−2), so differentiating in log x gives a nonnegative covariance, strict for positive x. Jensen gives the lower bound; the secant from 0 to F(h) gives the upper bound. In the enlarged moment class a point mass at x=F^(-1)(A/m) attains the lower bound, and a lottery between size zero and size h attains the upper bound. In an ordinary list the lower equality occurs whenever all positive weights are equal and their number produces the stated mass, with no diffuse part; the upper equality needs every actual positive atom to be h.

Since F(x)=(3/2)x+O(x²) and E(x)=(28/3)x²+O(x³), uniformly as h→0 this gives the concrete collar

    (112/27)(1−O(h)) A²/m ≤ B ≤ (56/9)(1+O(h)) hA.

Thus the mass-marked strip reads the third power sum (up to the next order); it is narrower than treating R and H separately to quadratic order. Strict positive branch inequalities on this strip can be certified by interval arithmetic on elementary logs and the monotone one-variable inverse, without a new prime search. Scope: branch comparison in the CRT model, not a tie decision or consecutive-prime assertion.
