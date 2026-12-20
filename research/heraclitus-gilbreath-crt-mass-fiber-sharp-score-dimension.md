# The cube-spaced fixed-mass score dimension is exactly 6/7

[Gauss's upper bound](https://github.com/eliottcassidy2000/math/blob/e27ae7cd2c2f26286381e37b95d500c5975c8612/research/gauss-gilbreath-crt-mass-fiber-score-dimension.md) applies to the whole fixed-mass fiber of prime tails with x_(i+1)≤C x_i^(4/3). The bound is attained for every sufficiently small fixed positive mass in the following precise sense.

**Theorem.** Fix C>2 and a finite background whose signed quadratic score coefficient W=4Z_1−16Z_2+16Z_4 is strictly negative. For sufficiently small fixed tail mass s_0>0, the set of raw scores of genuine shifted-prime tails of mass s_0 obeying the above spacing has Hausdorff dimension exactly 6/7. All primes may be required to be past a prescribed finite threshold. The theorem applies with the published spacing constant C=8192 in the crossover regime. It is about a whole class of banks at a common background, before the optimizer's zero-score constraint.

## A full annulus of children

At each remainder s choose **all** primes with x=1/(p−27) satisfying s−2s^(4/3)≤x≤s−s^(4/3). Their shifted denominators are in an interval of length asymptotic to s^(−2/3) at location asymptotic to 1/s. [Huxley's short-interval prime number asymptotic](https://doi.org/10.1007/BF01418933) applies at length comparable to location^(2/3), so there are ≍s^(−2/3)/log(1/s) choices, uniformly from a sufficiently small root onward. The next remainder u lies between s^(4/3) and 2s^(4/3). Every infinite branch exhausts the prescribed mass, uses distinct primes, and satisfies x_next≤C x^(4/3) once s_0 is small. In particular every child can be continued.

## Uniform separation in the score coordinate

With the history of a node included in its background, the raw score of a completion is

    U−Vs+W e₂ + O(su²),

where e₂ is the pair sum of the remaining weights and u=s−x. The error bound follows because a triple must use two slots outside the leading one, and higher elementary sums are bounded by that triple sum times the corresponding powers of s. All coefficient constants are bounded uniformly. The coefficient W stays bounded away from zero along the tree: multiplying the fixed background products by additional factors of total mass at most s_0 changes each product by O(s_0). Furthermore e₂=x(s−x)+O(u^(7/3)), because all pairs strictly after x use at least one slot beyond the leading slot of that residual annulus. Hence the error in replacing the full score by U−Vs+W x(s−x) is O(s^(28/9)). Distinct child weights differ by at least a constant times s² (their shifted denominators are distinct even integers comparable to 1/s), while the absolute derivative of x(s−x) on this annulus is at least s/2. Thus any two score cylinders rooted at different children have distance at least c s³, uniformly for small s. The image of each subtree is compact by uniform convergence of the products.

## A measure at all observation scales

Give each child equal conditional probability. Fix a small η>0, and shrink the working scale until the number of children is at least s^(-(2−η)/3). This is possible because the prime-count logarithm loses less than any fixed power. Restrict to a deep cylinder if necessary; it leaves the same fixed root mass and changes only the fixed background. The conditional probability of each child is at most s^((2−η)/3). Along the tree induction gives every node of remainder s probability O(s^(2−η)): if its child has remainder u≥s^(4/3), then s^(2−η) s^((2−η)/3)≤u^(2−η).

Let I be an interval of length ℓ. If it hits only one branch at all depths its measure is zero. Otherwise take the first node at which it hits at least two children (all mass it meets lies in that node). Separation gives ℓ≥c s³ and at most O(ℓ/s³) children hit. Thus

    μ(I) ≤ K min(s^(2−η), ℓ s^(−1/3−4η/3)).

The two expressions meet at ℓ=s^(7/3+η/3); by comparing ℓ to this scale the minimum is at most K ℓ^((2−η)/(7/3+η/3)). This handles the gaps between levels rather than inferring dimension from level counts alone. The mass-distribution principle gives the stated lower bound as η decreases to zero. The matching upper bound is the cited whole-fiber theorem.

Only the short-interval asymptotic on length x^(2/3) is used to count **possible next selected primes**. There is no statement about prescribed patterns on consecutive primes, no restriction to winning banks, and no assertion that two optimizer prefixes tie.

## The entire additive-read hierarchy is sharp as well

[Riemann's upper hierarchy](https://github.com/eliottcassidy2000/abstract-structures/blob/c707b90e409754601888a53b260e153e5de63174/abstract-concepts/gilbreath-crt-full-mass-fiber-moment-dimension.md) has a matching lower bound on the very same annulus tree. For an additive analytic read ΣF(x) whose first genuinely nonlinear term is c x^k with k≥2 and c≠0, subtract the linear term (constant across the fiber) and normalize F(0)=0. At a node of mass s the read differs from F(x)+F(s−x) by O(u^(k+1/3)). Indeed, in the remainder of mass u its first weight differs from u by O(u^(4/3)); use F'=O(u^(k−1)) there, and the sum of the later terms is O((u^(4/3))^k), which is no larger. The derivative of F(x)+F(s−x) with respect to x is bounded below in magnitude by a positive constant times s^(k−1) on the chosen annulus. Thus the child gap is ≫s^(k+1), since the error O(s^(4k/3+4/9)) is smaller for every k≥2. Repeating the interval argument with this new gap gives μ(I)≤K min(s^(2−η), ℓ s^(4(2−η)/3−k−1)); the transition is ℓ=s^(k+1/3+η/3). Therefore the Hausdorff dimension is exactly 6/(3k+1). This includes 3/5 for the cubic read and 6/13 for the quartic. No independence assumption is made on successive prime counts; the short interval estimate is used at each actual remainder.

## Sharp leading logarithmic gauge constant

[Euler's critical-gauge cover](https://github.com/eliottcassidy2000/math/blob/28980607fe60c769f6b2d2329deb7d76a6ae44be/research/euler-gilbreath-crt-critical-hausdorff-gauge.md) gives zero Hausdorff measure for the whole score fiber in gauge ℓ^(6/7) exp(c(log log(1/ℓ))²) when c<c_*:=1/(2 log(4/3)). The full-annulus tree gives **infinite** measure when c>c_*, leaving the equality case unresolved.

Indeed, along a node at depth n let L_i=log(1/s_i). Uniformly, L_(i+1)=(4/3)L_i+O(1); hence Σ_(i<n)L_i=3L_n+O(n+1) and Σ_(i<n)log L_i=(log L_n)²/(2log(4/3))+O(log L_n). The latter follows from log L_i=i log(4/3)+O(1) with a uniform bound, since the root is fixed large and each recurrence error is bounded. The actual child count is comparable to exp(2L_i/3)/L_i. Consequently a node at scale s has mass at most s² E(L), where E(L)=exp(c_* (log L)²+O(log L)) with a uniform upper constant. The same first-splitting-node argument now gives
```
 μ(I) ≤ K E(L) min(s², ℓ L s^(−1/3)).
```
For ℓ≤s^(7/3)/L but ℓ≥c₀s³ (the latter from the child gap), the right hand side is at most K E(L) L^(6/7) ℓ^(6/7). Here log log(1/ℓ)=log L+O(1), so every gauge parameter strictly above c_* absorbs the factor E(L)L^(6/7). For ℓ≥s^(7/3)/L use μ(I)≤K s² E(L) and that the same gauge is increasing at small scales. This proves positivity by mass distribution for every c>c_*. Comparing any two such parameters yields infinity for the larger, since their gauge ratio tends to infinity at small scales. The statement is for the raw score, not a set satisfying the zero-score constraint.
