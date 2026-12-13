# The mod-eight comparison mask is a punctured tensor code

[Euler's unscaled prime-gap screen](https://github.com/eliottcassidy2000/abstract-structures/commit/e86c42b7187863b0507c8daa3fd1d7e61457429b) says that at depth N=2^m an interior comparison can enter the mod-eight apex exactly when its Pascal coefficient is odd and the parent half-heights have opposite parity. The mask of eligible mixed contacts, as a function of the input parity tape, is a punctured binary tensor code. Its kernel, minimum distance, and minimum words have exact descriptions. It detects where a signed comparison is needed, not its sign or the size of the apex.

## Tensor identification

Extend the half-gap parity tape at the left by one dummy bit, completing N+1 bits b_0,…,b_N (the actual half-gap data are b_1,…,b_N). Let g_j=b_j XOR b_(j+1), 0≤j<N. The mixed contact at tick t and position j is (Δ^t g)_j over F₂, where Δ is adjacent XOR. Its coefficient is odd iff j is a submask of N−1−t, equivalently t&j=0. Thus at each binary place one chooses one of exactly three labels: neither mark, j-mark, or t-mark.

At the top place h=2^(m−1), split g=(L,R). The three respective sections of the contact mask are the masks of L, R, and L XOR R. Indeed a t-high mark applies Δ^h=1+shift^h, and a j-high mark shifts to the right half. This proves that the unpunctured mask is the m-fold tensor of (a,b)↦(a,b,a+b), the even binary length-three code. Equivalently it evaluates one multilinear form on all m-tuples of nonzero vectors of F₂². The raw wall is exactly the subcube with no j-mark; it is punctured, not set to zero. Choice of dummy b_0 affects only its deleted coordinates.

## Minimum distance and uniqueness after puncturing

The full code has dimension N and minimum distance N: recursively its word is (U,V,U+V), so a nonzero word with one zero section has at least twice the previous minimum weight, and one with three nonzero sections has more. Equality holds exactly for nonzero simple tensors.

Now put e for the j-mark vector in the three-symbol alphabet. The deleted cube consists of tuples with no coordinate equal to e. The kernel consists of zero and one nonzero simple tensor: vanishing off the deleted cube says the restriction of the form to x_i=e is identically zero for every i, so it factors at every position through the one-dimensional quotient F₂²/<e>. Therefore the punctured code has length 3^m−2^m and dimension 2^m−1. This also explains why the N actual half-gap parity bits encode the mask up to a shared complement (the maps with dummy fixed are rank N, and constant bulk is precisely the kernel after puncturing).

A nonzero punctured word has at least one active coordinate i, meaning that its e-slice there is nonzero. That slice is a full code of order m−1 and costs at least 2^(m−1) ones. If there are two active coordinates, one of their slices has a nonzero point outside the other slice: in any coordinate line through a nonzero point, even parity forces a second nonzero point. Then the total weight is strictly above 2^(m−1). With just one active coordinate, all other factors annihilate e, so there is exactly one punctured word for this choice of i, with weight 2^(m−1).

**Consequently the minimum distance is 2^(m−1), with exactly m words of that weight.** The same number is the minimum change in the gate mask between two distinct inputs modulo shared complement. No prime statistics are required. This is a separation result for the *parity-defined comparison mask*, not an error bound for the corresponding weighted sum of comparisons.

## Full-bank upper extremizers

Before puncturing, every coordinate line has even parity and length three, so weight is at most 2·3^(m−1). Equality means no zero coordinate line. Identify the nonzero input vectors with F₄*. For fixed values of the first m−1 vectors the last linear functional is Tr(Cx_m) for some C∈F₄*, by nondegeneracy of the trace pairing. As one other input varies, C ranges bijectively over F₄*: the associated linear map cannot send a nonzero input to zero. Write the nonzero field elements as powers of a generator. The exponent of C is now a function from F₃^(m−1) to F₃ whose coordinate lines are permutations. Each such line is affine of nonzero slope, so the function is multiaffine. Its coefficient in a given variable is multiaffine and nowhere zero; it must be constant, since any nonconstant multiaffine function has a line of nonzero slope and hence a zero. Therefore the exponent function is affine.

Equivalently all full maximizers are Tr(c x_m ∏_(i<m) x_i^ε_i) with c∈F₄* and each ε_i=1 or 2. Conversely these are multilinear over F₂ and all their input lines are nonzero. Thus the bound is attained and there are exactly 3·2^(m−1) full maximizers. This classifies the full bank only; it does not identify the maximum for the punctured geometry.

## Replay check

For every tape at m=1,2,3,4, the three-section encoder gives respectively 1,2,3,4 distinct minimum punctured words, at distances 1,2,4,8. The full maximum counts are 3,6,12,24. The punctured maxima on these small orders are 1,4,13,44; these are enumerations, not an asserted formula.

For an actual prime sequence the input bits b_j (j≥1) are successive XORs of the residue bits of odd primes modulo four. One can encode just their binary second differences, with no integer difference triangle, to reproduce the eligible bulk mask. The exact kernel and distance isolate which changes are possible in that mask; they do not determine what the signed surviving comparisons sum to.

## A local gluing rule with no hidden parity checks

A proposed binary labeling of the punctured bank comes from an input tape **iff every coordinate line lying wholly off the wall has even parity**. In particular the dual of the punctured code is generated by the weight-three checks that stay off the wall. This holds at all orders without a search for global dependencies.

Necessity follows from multilinearity. For sufficiency, call the wall alphabet {a,b}, with a+b=e. On each edge of the deleted binary cube, color the edge by the retained value at the point obtained by replacing the changed coordinate by e. To extend, the two endpoint labels must have XOR equal to this edge color. On a square varying coordinates i,j, the xor of its two opposite i-edge colors equals the retained cell with e in both coordinates, by the full j-line in the i=e slice; the opposite j-edge colors have the same xor by the other line. Hence each square has zero signed defect. Any paths on the cube with the same endpoints differ by swapping successive distinct coordinate toggles and cancelling repeated toggles. Integrating edge colors from one chosen binary vertex is therefore well-defined. This supplies every wall value, and the other choice at the initial vertex complements them all. The completed array satisfies every coordinate-line check, so repeated linear extension from {a,b} in each variable exhibits it as a multilinear form. This is a finite XOR gluing rule on the actual missing coordinates, not an assumption that a collection of independently chosen pair checks will always glue in general.

The gluing proof is a new link to the corpus's [rational-edge depth gauge](https://github.com/eliottcassidy2000/math/blob/11d5159ced7dee5f38697cc8d9c8884b6b395fd1/07-reflections/khinchin-duffin-schaeffer-rational-edge-berggren-lcm-synthesis-20260824.md): both integrate changes along a marked underlying graph, but in the present cube path independence is fully certified by named square relations, with its one residual gauge made explicit.
