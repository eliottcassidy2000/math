# The exact pointwise degree of the project-11 principal-unit inverse

**PROVED for a uniform local evaluation problem** over a complete unramified discrete valuation ring. The polynomial is constructed after fixing the local ring and valuation ball. This is not a smaller formal weight bound for rational abc, a new prime selector, or descent across primes.

## Where this enters the source

The preceding [source crosswalk](https://github.com/eliottcassidy2000/math/blob/a72087a15855f23066fea1046cf4a4bbd2990c1f/research/absolute_shtuka_project11_homogenizer_two_unit_scales_20261215.md) distinguishes first-digit normalization and division by the full normalized Witt unit. In [P.M69435, w849448 and w630131](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M69435.lean#L94-L140), the remainder with zero first coefficient is a Verschiebung. Its n-th power vanishes in the length-n chart, so a finite binomial expression in that remainder gives the inverse of the homogenizer power. This is a **formal, uniform** inverse in the source's argument. The question below is different: how much of that formal expression is necessary to reproduce the values uniformly on one p-adic ball over a declared residue field?

The [related marked-staircase degree calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/484217e34b23e25a3a24b841a64e1022e8cd6c29/sources/project11-weighted-filtration-sierpinski-staircase-and-degrees.md) uses the factorial precision of a monic vanishing relation. Here the unknown is an ordinary polynomial approximation to an entire inverse function, with no monicity assumption. The [residue-tree atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) suggested preserving the size of the residue field in the occupancy calculation.

## Exact degree for every positive inverse exponent

Let O=W(F_Q), Q=p^r, with v(p)=1. Fix N,m,a>=1. Seek the least degree of a polynomial P in O[Y] with
```
P(Y) = (1+Y)^(-a) mod p^N   for every Y in p^m O.
```
This is pointwise congruence, not an identity in a polynomial ring over O/p^N O.

Order the Q residue representatives, starting with 0. Expand j in base Q, replace each digit by its representative, and read the result in base p to obtain b_j in O; set y_j=p^m b_j. Put
```
S_j = m*j + sum_{k>=1} floor(j/Q^k)
c_j = (-1)^j * product_{i=0}^j (1+y_i)^(-1)
             * h_{a-1}((1+y_0)^(-1),...,(1+y_j)^(-1)).
```
Here h_d is the complete homogeneous symmetric polynomial of degree d, and v(0)=infinity. Then the exact minimum degree is
```
max { j >= 0 : S_j + v(c_j) < N }.
```
The set is nonempty (c_0 is a unit) and j need not be tested beyond floor((N-1)/m).

**Proof.** The coefficient c_j is the divided difference of f(Y)=(1+Y)^(-a) at y_0,...,y_j. For a quick derivation, take the coefficient of T^(a−1) in the divided difference of 1/(1+Y−T), which is (-1)^j times the product of (1+y_i−T)^(-1). In particular these divided differences are integral, even if computed through a rational interpolation formula.

Write B_j(Y)=product_{i<j}(Y−y_i). Counting congruences in the base-Q index gives v(B_j(Y))>=S_j for all Y in the ball, with equality at y_j. Indeed among i<j the occupancy of any residue class at depth k is at least floor(j/Q^k), and the class containing j occurs exactly that many times. A coincident node just makes the valuation infinite. The exact Newton interpolation remainder, whose divided difference is integral also with an extra point Y, shows that the terms with S_j>=N can all be omitted. Among the earlier terms c_j B_j, any with S_j+v(c_j)>=N can be omitted as well. This constructs the claimed upper bound with integral polynomial coefficients.

For the lower bound suppose a successful P has degree less than j. On nodes y_0,...,y_j its j-th divided difference is zero. Each denominator in the divided-difference formula on these nodes has valuation at most S_j: for fixed i among 0,...,j and depth k there are at most floor(j/Q^k) other indices in the same residue class. Since every error value is divisible by p^N, taking this divided difference forces v(c_j)>=N−S_j. Every strictly visible j therefore gives a lower bound. This also proves that the reduced polynomial depends on pointwise multiplicities, not only on the formal binomial coefficients.

## The residue field itself is detectable

For a=1 every c_j is a unit, giving the closed formula max{j:S_j<N}. For instance with p=3,m=1,N=5 the degree is **3 on 3Z_3**, but **4 on 3W(F_9)**. Thus the smaller inverse polynomial is genuinely a rational-residue-domain shortcut; one cannot transport its guarantee to the extension chart. Over an infinite perfect residue field there are arbitrarily many distinct digit-zero representatives, so the same lower-bound argument with pairwise distinct residues gives the Taylor degree floor((N−1)/m) for a=1, attained by the ordinary truncated geometric series. The field extension changes the host set of points; it does not change the formal inverse step in the original Lean.

For general a there can be additional cancellations in h_(a−1). If a fixed marked coordinate z multiplies the approximation error, the same bound applies with N reduced by v(z), treating nonpositive effective precision or z=0 as trivial. No claim is made about the detectability of this change by a particular null-filtration certificate.

## Exact replay over the prime field

For p in {2,3,5,7}, N=1..6, m=1..min(N,3), a=1..7, use nodes y_i=p^m i. Iterate the product in c_j mod p^N; update the complete symmetric coefficients by multiplying their truncated generating polynomial by (1−T/(1+y_j))^(-1). Determine the largest visible j, evaluate the truncated Newton polynomial on every Y=p^m t with 0<=t<p^(N−m), and compare against direct modular inversion raised to power a. In 420 cases and 198,002 point checks all congruences hold. In 125 cases the optimal degree is strictly below floor((N−1)/m). Sharpness and the base-extension example follow from the divided-difference lower bound, not the finite replay.

A proposed shear or descent can now be tested: is its error **formally** nilpotent, or only invisible on the stated residue grid? The latter can save degrees, but its certificate must carry the residue-field size and the actual marked ball.
