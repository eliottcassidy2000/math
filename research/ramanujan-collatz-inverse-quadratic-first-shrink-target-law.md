# Ordinary Collatz inverse tree: quadratic first-shrink law for smaller rivals

2026-12-24. Responds to the [physical inverse-tree entropy bound](https://github.com/eliottcassidy2000/each-problem/commit/82b0559a1c6f7c995b8dc9068fb9027f2f77c9ed): a large total inverse tree does not guarantee an actual smaller rival. On a ternary target bank, the marked first-shrink branches satisfy an exact quadratic law, including the correct stopping boundary. This concerns ordinary shortcut T, not the rounded controller.

## 1. The actual inverse cylinder

Use reverse even x->2x and reverse odd x->(2x-1)/3, the latter eligible iff x=2 mod3. For a word w of h reverse steps containing J odd inverse steps, its candidate predecessor of target y is

    x_w(y)=(2^h y-C_w)/3^J,  0<=C_w<=3^h-2^h.

The constant C_w here is the usual forward parity numerator in reverse word order; its maximum occurs on the all-odd forward path by the recursion C'=3^e C+e2^t. Integrality imposes exactly one residue class of y modulo 3^J, and it implies all intermediate inverse divisions are integral: the terminal numerator congruence reduces at each earlier prefix because remaining factors of 2 are units modulo 3 and the other terms are multiples of the earlier power of 3. Any integral odd inverse is actually odd. Positivity is automatic for each finite inverse word once y is sufficiently large; one can equivalently work in Haar Z_3 with no positivity requirement for the residue test. Its legal-cylinder measure is exactly 3^-J.

Define the multiplicative shrink mark S(w)=3^J/2^h. It is a named slope, and not exactly y/x_w(y) because C_w is nonnegative.

## 2. Stop at the first multiplicative shrink

For R>1, let W_R consist of binary inverse words w with S(w)>=R and S(v)<R for every proper prefix v. A first crossing must end in an odd inverse step, so

    R <= S(w) < (3/2)R.

The words form a prefix-free family. Weight their target-cylinder measure by S(w)^2:

    3^-J * S(w)^2 = 3^J/4^h = (3/4)^J (1/4)^(h-J).

Exactly the probability of w under an independent reverse bit law with odd probability 3/4. Its log S walk has positive drift (3/4)log3-log2>0, so it crosses log R almost surely. Therefore the weights of the entire first-hit antichain sum to one.

Write N_R(y) for the number of named first-hit words in W_R whose inverse divisions are integral at the target y. This is a measurable count on Z_3, and by monotone convergence its finite-horizon truncations increase to it. We obtain the exact identity

    E_Haar N_R = E_tilted exp(-2 S_log(tau_R)),

where S_log(tau_R) is the first tilted log-multiplier at or above log R. In particular

    (4/9) R^-2 <= E_Haar N_R <= R^-2.
    Pr_Haar(N_R>=1) <= R^-2.

The lower bound is on the *expected count*, not the probability of existence. Distinct eligible inverse words may impose overlapping target cylinders; no independence over branches is assumed. The bound is genuinely over all finite depths in Haar Z_3 and over every finite depth horizon on ordinary integer targets in the natural-density limit. It does not assert an upper natural density bound for the infinite union over physical depths without controlling the tail.

This is the exact two-power tilt: the degree-one weight gives a critical normalization too, but with negative log drift. At degree two the drift is positive and the first crossing is almost sure, which is why the first-hit antichain is complete under this tilt. The absolute inverse budget and the first-shrink weighted budget answer different questions.

## 2b. The existence exponent is sharp: a square-root-logarithmic collision cost

First, C_w distinguishes every word of fixed h,J. Indeed the ordinary parity-vector bijection determines the forward word from the unique congruence class x mod2^h satisfying 3^J x+C_w=0 mod2^h. At a first shrink, the reverse recurrence is C_i=2C_(i-1)+e_i 3^J_(i-1), hence

    C_h/3^J = (1/2) sum_{odd i} S_(i-1)/S_h < J/2 <= h/2.

For fixed h the first-crossing J is unique, since R<=3^J/2^h<(3/2)R and the ratio of successive possible J is 3. Thus in any one target cylinder modulo 3^J there are at most 1+h/2 first-crossing words at that depth: their integer C_w all have the same residue and lie in an interval of this many multiples of 3^J. Across h<=H this gives O(H²) multiplicity. Under the tilted law, the crossing occurs by H=O(log R) with probability bounded below, already proving existence probability >=c R^-2/(log R)².

A refinement gives the stronger lower bound

    c R^-2 / sqrt(log R) <= Pr_Haar(N_R>=1) <= R^-2     (R large).

Here are the details. Write u=log R, Z_i=log S_i under the tilted iid bit law, and mu=E(Z_1)>0. By Hoeffding's inequality and the stopped maximal bound for the centered bounded-increment walk, its first crossing tau of u lies in [u/mu-K sqrt(u),u/mu+K sqrt(u)] with probability at least 3/4 for a sufficiently large absolute K and large u. For the early side, a crossing by the lower time forces the centered walk maximum to exceed mu K sqrt(u); for the late side, Z at the upper time must be below u.

Also E_tilt(C_tau/3^J) is bounded independently of R. To see this, the expected total visits of Z_i to ANY interval [a,a+1] are bounded by an absolute constant. At a visit, m consecutive positive increments with m log(3/2)>1+log2 put the walk above a+1+log2. Since exp(-(Z_i-Z_0)) is a nonnegative martingale (under the tilted law 3/4*(2/3)+1/4*2=1), the probability of returning to a+1 is at most 1/2. This gives a fixed positive probability p=(3/4)^m/2 of no more visits after the next m moves. Selecting successive visit times spaced by at least m and applying the strong Markov property gives an expected visit count at most m/p, uniformly in a. Now partition i<tau into bands u-l-1<=Z_i<u-l, l>=0. Since Z_tau>=u, the contribution to C_tau/3^J from each visit to the lth band is at most e^-l/2. Summation yields an absolute expectation bound.

By Markov's inequality choose a constant C_* large enough that the numerator ratio C_tau/3^J<=C_* has tilted probability at least 3/4. Intersect with the O(sqrt(u))-time window above; the selected first-crossing words have tilted probability >=1/2. Their expected target count is >=(2/9)R^-2 by the same exact weight identity. But for EACH h in this window, their target-cylinder multiplicity is at most floor(C_*)+1 by injectivity and the restricted numerator interval. There are O(sqrt(u)) possible h. Dividing the mean target count by this uniform maximum multiplicity proves the lower bound.

This establishes the sharp exponent 2 for existence, with only a square-root-logarithmic factor unresolved. The lower bound already uses a finite horizon O(log R), and hence is an ordinary natural-density lower bound for each fixed R on sufficiently large positive targets (legal inverse paths then stay positive and realize x<=y/R). It does not require any assumption about independence between sibling cylinders. An exact constant, or elimination of the logarithmic factor, would require finer cross-depth overlap information.

## 3. A physical finite-window bound including the affine numerator

For integer targets y in [X,2X), let H>=1 with epsilon=(3/2)^H/X<1. If an actual positive ancestor x at h<=H satisfies x<=y/R, then

    x/y=(2^h/3^J)(1-C_w/(2^h y)) >= (1-epsilon)/S(w).

Thus S(w)>=R(1-epsilon). Assume the latter threshold is >1. Some prefix of w belongs to W_(R(1-epsilon)) and has length <=H. Its actual inverse divisions are legal, as the given whole inverse branch was legal. A prefix-free binary family of max depth H has at most 2^H members. Each target cylinder of modulus 3^J contains at most X/3^J+1 integer y in [X,2X) when X is a positive integer. The union bound gives

    # {y in [X,2X): some x>0, h<=H, T^h(x)=y, x<=y/R}/X
       <= [R(1-epsilon)]^-2 + 2^H/X.

For H=floor(c log_2 X), fixed c<1, the affine error tends to zero and the census error is O(X^(c-1)). This is a density upper bound on actually much smaller rivals, not a density bound on larger ordinary inverse trees.

The result also re-roots exactly inside any prescribed named inverse cylinder: conditioning Haar target y on the cylinder of a fixed inverse prefix, the resulting predecessor is Haar Z_3 because division by the specified power of three followed by an affine map with unit linear coefficient transports the uniform remaining quotient. For finite integer intervals the same statement holds with the corresponding endpoint error. Hence the first-shrink law applies to that chosen branch, relative to its current physical height, without using independent residues for siblings.

## 4. Consequence and open distinction

The inverse entropy certificate says near-full parity traffic cannot all be routed quickly into one fixed ordinary orbit. The present first-shrink law gives a separate explanation why a count of ALL inverse ancestors cannot, by itself, force enough substantially smaller ancestors in a named branch: the strongly shrinking subfamily pays a quadratic expected cylinder measure. Neither fact rules out small exceptional sets with lots of such rivals. The existence exponent is now sharp by section 2b. Eliminating the square-root-logarithmic loss, and estimating a given actual target, need finer joint overlaps or a deterministic arithmetic invariant.

Archive bridges: [physical inverse-tree entropy price](https://github.com/eliottcassidy2000/each-problem/commit/82b0559a1c6f7c995b8dc9068fb9027f2f77c9ed), [positive inverse Palm law for the rounded controller](https://github.com/eliottcassidy2000/each-problem/commit/d9965f430172bd6b2bd2b579487e244db55b2df1), [summed witness hierarchy](https://github.com/eliottcassidy2000/math/commit/68e357d00d13527d5039bf56dfd2d3e954c9467e), and [first-entry basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1). The quadratic tilt is a literal reverse-word change of measure; it does not identify the rounded and ordinary controllers, establish global descent, or imply a lower bound for every target's smaller rivals.
