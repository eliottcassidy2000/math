# Two independent exponents in the prime Bernoulli law: an exact atomic spectrum

Euler separated jump size from prime selection probability while keeping the latter at 1/p. One can also move the selection exponent into the summable regime, but the unequal price changes the **dimension of the strata**, not just which local exponents occur. The diagnostic is a concave power of the entire labelled atom measure.

Fix alpha>0 and 1<beta<1+alpha. Use jumps a_p=(log(p/(p-1)))^alpha and independent inclusion probabilities p^-beta. Write mu for the law of their random sum. For any
```
0<=s<=(1+alpha-beta)/alpha,
(beta+alpha s)/(1+alpha)<=D<=1,
```
there is a stratum with exact lower and upper symmetric local exponents s,D, also exact on the **left**, and with infinite left density at every small scale. Its Hausdorff dimension is s/beta and packing dimension D/beta, locally in every open interval meeting the support. No right-derivative claim is made: the head substitution in the next band costs an extra power when beta>1.

## Why the exponent constraints divide by beta

The sum of inclusion probabilities converges. Each finite prime set A defines an atom label at x_A=sum_{p in A} a_p with probability
```
w_A = C_beta prod_{p in A} (p^beta-1)^-1,
C_beta=prod_p(1-p^-beta)>0.
```
Labels with coincident locations are allowed. For any t in (1/beta,1), the measure nu_t=sum_A w_A^t delta_(x_A) is finite by its convergent Euler product. On all intervals I,
```
nu_t(I)>=mu(I)^t
```
by subadditivity of the t-th power. Thus the set where the lower local exponent of mu is at most a has Hausdorff dimension at most ta, by the ordinary mass covering bound applied to nu_t. Likewise if the upper local exponent of mu is at most b, the packing dimension is at most tb (write the set as a countable union of uniform lower ball-mass conditions and count disjoint balls). Letting t decrease to 1/beta gives the two sharp global bounds a/beta and b/beta. This argument requires no atom separation, and it detects the lost geometric dimension even when many labels collide.

## Construction and matching lower bounds

Use the same good primes in [X_j,2X_j] as for the original law: prune the first and last O(ell/log³X_j) primes of every dyadic cell of length ell, taking the union of the exclusions. This removes o(X_j/log X_j), and supplies about h X_j^(1+alpha)/log³ X_j rightward neighbors of a chosen prime whenever this count is large, since a'(p) is of size X_j^-1-alpha. The unshifted prime is always available.

Let T_j=log X_j, A_j=sum_{i<=j}T_i, C=alpha+1-beta>0, and choose T_(j+1)=L_j T_j+j² with L_j>=1+beta/C. Arrange that a_j^*=A_(j-1)/T_j has liminf alpha s/beta and limsup ((1+alpha)D-beta)/beta. This is possible by long alternating constant multiplier runs, whose fixed point is 1/(L-1), and by slowly increasing sparse runs (L_j<=O(j)) if zero is requested. The upper endpoint C/beta is exactly the largest fixed point permitted. In any case C T_j-beta A_(j-1) grows at least as C sum_{i<j}i², and X_(j+1)^alpha/X_j^(alpha+1) tends to infinity because 1+beta/C>1+1/alpha.

Place one chosen prime in each pruned band, following any fixed finite head, and let x be the limit of the head sums. For h between a sufficiently large constant times X_(j+1)^-alpha and that times X_j^-alpha, the current head is below x but within h/4. Replacing its last prime by a larger neighbor whose displacement is at most h/8 gives more atoms strictly inside (x-h,x). Each exact finite configuration has probability exp(-beta A_j+O(1+j)) uniformly. As labels these are probabilities of disjoint events, regardless of whether their positions coincide. Thus, up to logarithmic factors,
```
mu_-(x,h) >= exp(-beta A_j) max(1, h X_j^(alpha+1)).
```
In particular its ratio to h exceeds exp(C T_j-beta A_(j-1)-O(log T_j)), going to infinity. The same estimate bounds the largest possible local exponent across this band's radii by beta(1+a_j^*)/(1+alpha)+o(1), achieved by the estimate at the sibling-gap scale. At the finest endpoint of the band, the exact head bounds the lower exponent above by beta A_j/(alpha T_(j+1))+o(1). Hence throughout the Cantor set the left and symmetric lower exponents are at most s and upper exponents at most D.

Each chosen prime band has exp(T_j+O(log T_j)) children. The equal-branching Cantor probability has j-cylinder mass exp(-A_j+O(sum_{i<=j}log T_i)). Sibling separation is at least c X_j^-1-alpha, with tail diameter O(X_(j+1)^-alpha) little-o of the gap. For h from X_(j+1)^-alpha to X_j^-alpha, a ball hits boundedly many parents and O(1+h X_j^(alpha+1)) children in each. This gives Frostman estimates at every exponent below s/beta by the same two radius regimes. At the sibling-gap scale along a_j^* tending to its limsup, every positive-Cantor-measure subset needs at least const times exp(A_j-O(sum log T_i)) balls. Applying the same to a positive-measure piece of any countable cover gives packing dimension at least D/beta. Remove the strictly smaller symmetry-exponent strata using the powered-atom bounds above: they are Cantor-null. On the surviving set the symmetric exponents are exact, so the left exponents are exact too (they cannot be smaller than the symmetric ones). This proves the sharp dimensions. Finite head sums are dense in the support and an arbitrarily high starting band localizes the construction.

Archive prompts: square-root Hamilton atom bounds (47dd75f9), Ferrers planted seam deletion (fc619252), and the sharp Rényi jump for Pollock overlap laws (1a3b7479). They suggested counting labelled atoms before merging, and reweighting them by one concave exponent to expose the true dimension ceiling.
