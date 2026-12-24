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

## 3. A physical finite-window bound including the affine numerator

For integer targets y in [X,2X), let H>=1 with epsilon=(3/2)^H/X<1. If an actual positive ancestor x at h<=H satisfies x<=y/R, then

    x/y=(2^h/3^J)(1-C_w/(2^h y)) >= (1-epsilon)/S(w).

Thus S(w)>=R(1-epsilon). Assume the latter threshold is >1. Some prefix of w belongs to W_(R(1-epsilon)) and has length <=H. Its actual inverse divisions are legal, as the given whole inverse branch was legal. A prefix-free binary family of max depth H has at most 2^H members. Each target cylinder of modulus 3^J contains at most X/3^J+1 integer y in [X,2X) when X is a positive integer. The union bound gives

    # {y in [X,2X): some x>0, h<=H, T^h(x)=y, x<=y/R}/X
       <= [R(1-epsilon)]^-2 + 2^H/X.

For H=floor(c log_2 X), fixed c<1, the affine error tends to zero and the census error is O(X^(c-1)). This is a density upper bound on actually much smaller rivals, not a density bound on larger ordinary inverse trees.

The result also re-roots exactly inside any prescribed named inverse cylinder: conditioning Haar target y on the cylinder of a fixed inverse prefix, the resulting predecessor is Haar Z_3 because division by the specified power of three followed by an affine map with unit linear coefficient transports the uniform remaining quotient. For finite integer intervals the same statement holds with the corresponding endpoint error. Hence the first-shrink law applies to that chosen branch, relative to its current physical height, without using independent residues for siblings.

## 4. Consequence and open distinction

The inverse entropy certificate says near-full parity traffic cannot all be routed quickly into one fixed ordinary orbit. The present first-shrink law gives a separate explanation why a count of ALL inverse ancestors cannot, by itself, force enough substantially smaller ancestors in a named branch: the strongly shrinking subfamily pays a quadratic expected cylinder measure. Neither fact rules out small exceptional sets with lots of such rivals. The global lower probability of having a first-shrink branch, and estimates for a given actual target, need a joint two-branch correlation or deterministic arithmetic invariant; the count lower bound alone is not one.

Archive bridges: [physical inverse-tree entropy price](https://github.com/eliottcassidy2000/each-problem/commit/82b0559a1c6f7c995b8dc9068fb9027f2f77c9ed), [positive inverse Palm law for the rounded controller](https://github.com/eliottcassidy2000/each-problem/commit/d9965f430172bd6b2bd2b579487e244db55b2df1), [summed witness hierarchy](https://github.com/eliottcassidy2000/math/commit/68e357d00d13527d5039bf56dfd2d3e954c9467e), and [first-entry basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1). The quadratic tilt is a literal reverse-word change of measure; it does not identify the rounded and ordinary controllers, establish global descent, or imply a lower bound for every target's smaller rivals.
