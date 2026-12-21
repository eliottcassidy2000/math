# Two hidden pairs: the eventual optimum uses two adjacent cut sizes

[Littlewood's parallel asymptotic](https://github.com/eliottcassidy2000/math/blob/f9e77cba0d7472bd2b8382ed99e031de8c7f563d/research/littlewood-two-hidden-pairs-sharp-large-site-distance.md) finds the same leading constant; here the adjacent-grid maximum certifies the exact optimizer for every sufficiently large n. [Hardy's finite cases](https://github.com/eliottcassidy2000/math/blob/89b30a81e2351f9f02a585acd0776d1b57b2e411/research/hardy-two-hidden-pairs-dual-drops-third-type-at-26.md) track its small-board transition.

The [ten-site exact bank](https://github.com/eliottcassidy2000/math/blob/e5a28994492fc82104716ddd233a9bb0cd6192ea/research/two-hidden-pairs-ten-sites-optimal-mixed-parity-bank.md) needs three witness types and skips a cut size. In contrast, **for every sufficiently large n, the exact optimal relative fixed distance uses only the witness types 4 and 2,2,2 and only the two adjacent cut sizes bracketing their crossing near n/2−√n/2**. If a cut lands exactly on the crossing, it can be used alone. The optimal value is
```
1/4 + 1/(6 n²) + O(n^(-3)).
```
Exact replay certifies the two-adjacent recipe at n=33 and every n from 35 through 1024; the candidate fails at 34. The uniform certificate below closes the remaining range n≥1024, so the sharp eventual cutoff is 35. It does not claim integer-bank uniqueness or minimal replication.

## The two cubic witnesses

Average over all name permutations first. Let x=k(n−k), q=x−n+1, N=n−2, and (v)_j=v(v−1)⋯(v−j+1). For union component types 4, 3,2, and 2,2,2, respectively, the separation probabilities of a uniform size-k cut are
```
A = 4xq/(n)_4
B = 2x[(n−2)(n−3)−2q]/(n)_4
C = 4x[(N)_4+ (−4N²+16N−20)q+4q²]/(n)_6.
```
For A the two induced partitions of the four sites each contribute two choices. For B the distinguished two endpoints must be on opposite shores and the shared edge must be uncut. For C exactly one of two private edges must be cut and both remaining edges must be uncut; conditional on the split endpoints, the count is (a)_4+(b)_4+2(a)_2(b)_2 with a=k−1, b=n−k−1. This yields the stated polynomial.

Put z=(k−n/2)²/n and M=(A+2C)/3, F=A−C. On any bounded z-interval, with polynomial coefficients differentiable termwise,
```
A = 1/4 + (1/2−2z)/n + (5/4−8z+4z²)/n² + O(n^−3)
C = 1/4 + (z−1/4)/n + (−1+7z−4z²)/n² + O(n^−3)
M = 1/4 + (−1/4+2z−(4/3)z²)/n² + O(n^−3).
```
In particular F has a unique local zero z*=1/4+O(1/n), because its leading derivative is −3/n. The bracketing attainable z values z_-,z_+ are both 1/4+O(n^−1/2). Put mass on their cut layers so the average of F is zero; if one value is zero a single atom suffices. The averaged z equals 1/4+O(1/n) by the expansion of F. This averages M to 1/4+1/(6n²)+O(n^−3). Since A+B=2x/(n)_2, the n⁻¹ term of B vanishes identically, and its n⁻² term at z=1/4 is 1/2. Thus B has strict slack for large n. Each of the other five types has limiting separation 3/8: the union has four independent connectivity constraints and each individual matching has two.

## Global dual, not just a local approximation

Choose λ so λA+(1−λ)C takes equal values at the adjacent z_- and z_+. In the single-point case choose it to have zero derivative there. From the divided differences above,
```
λ = 1/3 + 4/(9n) + O(n^(-3/2)).
```
It is in (0,1). The scaled function n²(λA+(1−λ)C−1/4) is an exact cubic in z. Its quadratic coefficient tends to −4/3, by the coefficient expansions for M and F (the leading term of F is linear). Its cubic coefficient is nonpositive: it comes only from (1−λ)C, whose highest x coefficient is positive and x=n²/4−nz. Hence this function is strictly concave on all z≥0 for large n. Two equal adjacent sampled values are global maxima among the discrete cut layers; the tangent argument handles a single point. The primal is supported there and equalizes A,C, so it attains the global dual value. All symmetrized weights are rational and can be realized by replication of the finite layers.

## Exact replay

All probabilities can be multiplied by (n)_8, allowing integer-only tests. The output examples are n=35: layers 14,15, value 30863/123420; n=100: layers 45,46, value 165671622/662649001. The following independently checks the stated finite range. The dual score is multiplied by a negative denominator, so the verification uses >=.
```python
from itertools import product
from math import prod
parts=[(4,),(3,2),(2,2,2),(5,),(4,2),(3,3),(3,2,2),(2,2,2,2)]
def ff(a,b): return prod(a-j for j in range(b))
def rows(n,k):
    def same(A):
        j=sum(A)
        S=[sum(s*c for s,c in zip(bits,A))
           for bits in product((0,1),repeat=len(A))]
        return ff(n-j,8-j)*sum(ff(k,i)*ff(n-k,j-i) for i in S)
    B=same((2,2))
    return [2*(B-same(A)) for A in parts]
bad=[]
for n in range(26,1025):
    a=b=n//2
    X=Y=rows(n,a)
    while X[0]>X[2] and a>1:
        b,Y=a,X
        a-=1
        X=rows(n,a)
    L=Y[2]-X[2]; D=X[0]-X[2]-Y[0]+Y[2]
    W=Y[0]-Y[2]; V=-D
    if not (D<=L<=0 and 0<=W<=V and V>0):
        bad.append(n); continue
    def primal(j): return X[j]*W+Y[j]*(V-W)
    def dual(z): return z[0]*L+(D-L)*z[2]
    if (min(primal(j) for j in range(8)) < primal(0) or
        min(dual(rows(n,k)) for k in range(1,n//2+1)) < dual(X)):
        bad.append(n)
assert bad == [26,27,28,29,30,31,32,34]
```

## Uniform certificate from 1024 onward, closing the cutoff at 35

Put t=1/n, X=1/4−zt, Q=X−t+t², P_(a,b)=∏_(j=a)^b(1−jt), and D=P_(0,5). On the common denominator D the three numerators are
```
a = 4 X Q P_(4,5)
b = 2 X P_(2,5) − a
c = 4 X [P_(2,5) + (−4+32t−68t²)Q +4Q²].
```
Here are rational enclosures, all in units 1/1000, for 0≤t≤1/1024; remove the indicated powers of t by polynomial divisibility before taking the box.
```
(a−c)/t at z=.24                (21,38)
(a−c)/t at z=.26                (−39,−21)
∂c/∂z /t on z∈[.20,.30]        (989,1001)
∂(2a+3c)/∂z /t there           (−1003,−980)
(3b−a−2c)/t² there             (165,1790)
.753D−a−2c there               (2,4)
```
Replay by expanding each polynomial into monomials C_ij t^i z^j. For i=0 enclose the monomial by sorting C_0j times the two z endpoint powers; for i>0 sort 0 and C_ij(1/1024)^i z_max^j. Add the interval bounds over i,j. These inequalities were checked with integer arithmetic after clearing denominators.

The first two inequalities and the derivative bounds give a unique crossing in [.24,.26]. A step to either neighboring z-grid point changes z by at most 2√(.26/1024)+1/1024<.034, so both are in [.20,.30]. The derivative bounds also imply 0<λ<2/5 for the equal-height dual (the usual secant or tangent). Its z² coefficient is strictly negative: that of C relative to that of A is (−n²+24n−60)/((n−4)(n−5)), smaller than −9/10. Its z³ coefficient is nonpositive, so concavity is global. The last two inequalities give B>M and M<.251 at both neighboring layers.

For any other comparison type, its separation probability in independent fair cuts is 3/8. On the relevant k layer, the probability of each word on at most eight named sites under independent Bernoulli(k/n) exceeds its fair probability times (.965)^8, since |k/n−1/2|≤√(.30/1024)<.0175. Sampling that word without replacement changes total variation by at most 28/n: couple sampling with replacement and exclude repeated draws. The true separation is therefore at least (3/8)(.965)^8−28/1024>.254>.251. This closes every constraint for n≥1024. Combined with the finite replay, the adjacent rule applies at n=33 and **every n≥35**; it fails at 34.

## Labeled rigidity eventually fails, even without more tests

On a supported layer of size k≤n/2 with k≥9 (and k≥10 if balanced), mark nine disjoint pairs of sites and fix k−9 further sites. Form the 2^9 cuts that choose one endpoint per marked pair along with the fixed sites. Give each such cut sign (−1)^(number of second endpoints chosen). Every labeled comparison is a function of at most eight sites (the union of two matchings), hence leaves some marked pair entirely untouched. Flipping that pair cancels the signed contribution, for every comparison separately. The total bank length and layer count are unchanged as well. For a balanced layer, the k−9 fixed included sites are nonempty, so no two displayed subsets are complementary. Thus the trade is valid even after identifying balanced complements. In particular the [24-site optimum](https://github.com/eliottcassidy2000/math/blob/058c228e68cccaa55574505b2438ba22b9e3dd1a/research/lagrange-hidden-two-pairs-23-24-puncturing-plateau.md) has a positive balanced size-twelve layer and is not labeled-rigid. Adding the signed trade to any exact symmetric bank with positive integral multiplicity on the layer yields a different nonnegative integer bank of exactly the same length and exactly the same full labeled distance matrix. Thus the small-board rigidity has a genuine large-board failure, even on the eventual uniquely prescribed aggregate support. This does not decide whether a nonsymmetric bank can attain with less replication.

## Three different archive mechanisms

* [Fourier rigidity at nine sites](https://github.com/eliottcassidy2000/math/blob/a6fba45c232dd8520f643c4c43e0fa33ce7f658d/research/two-hidden-pairs-nine-sites-fourier-rigidity-and-puncturing.md) asks which asymmetric banks attain; tightness here eliminates every other cut *size*, not every variation within a size.
* [Supporting-face capacity, atlas C12](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) is literal: the exposed face of the distance polytope eventually uses the two neighboring layer columns, and forces zero mass on all others.
* [Discrete Gilbreath cutoff comparison](https://github.com/eliottcassidy2000/math/blob/4b935c9dff907abe7b95547ac06a6ee07fd26872/research/gilbreath-critical-tilt-unique-discrete-wheel-switch.md) motivate keeping the sampled crossing separate from the continuous center. Here the concavity argument justifies the discrete choice; it does not transfer any prime-density estimate.
