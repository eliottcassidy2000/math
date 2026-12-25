# Sublinear physical replacement blocks preserve the slope exponent

[Ramanujan's capped-word lower bound](https://github.com/eliottcassidy2000/math/commit/fa43279118b472844e954c7abf146a2328a61b22) protects all physical same-duration, same-depth replacements of width o(n/log n). One can protect *every* width w=o(n) by bounding the time of entire blocks, not the maximum individual token. The comparison bank may simultaneously have depth R=o(n) against prefixes of depth k≥j. The same assumptions on an accepted all-ones initial cylinder and finitely fixed CRT marks are used.

## Local time bound before rotation

Put θ=log₂3 and let N be the length of a suffix to be chosen. Use iid positive geometric tokens with tilted mean θ, so p=1/θ, q=1−p. The law conditional on total m=floor(θN) is uniform on all m-compositions with N positive parts. The tilt has finite exponential moments. For instance t=ln(4/3) satisfies E exp(t h)=p e^t/(1−q e^t)≤exp(2t), since q<3/7. So for any cyclic w-block,

    P(block duration > 2w + 4 log(N)/t) ≤ N^(−4).

Union over all N cyclic starts. The probability of total m under the tilt is Θ(N^(−1/2)) by the exact negative-binomial mass and Stirling. Therefore conditioning on total m leaves a 1−O(N^(−5/2)) fraction obeying this time cap on *all* cyclic w-blocks. By positivity the same cap holds for every shorter block. This set is invariant under rotation. For the walk with increments θ−h, a cyclic rotation after a minimum yields all strictly positive prefix sums: total θN−m>0, and finite partial sums never tie. Hence at least one in every N rotations is a legal suffix. All compositions have original Haar weight 2^(−m), giving a lower bound c λ^N N^(−3/2) with λ=.9465045768325843, just as in the previously proved [slope law](https://github.com/eliottcassidy2000/math/commit/12ae4b79605d8b3f1aacd5fca6ac1ab69728684c).

## Prepend a buffer

Use n=L+N, where L is an all-ones buffer of size C(R+w+log n+1), with a sufficiently large absolute C; if necessary enlarge it to include the fixed accepted prefix. Then L=o(n). It passes every indicated slope guard on its own; during the suffix its slack of (θ−1)L makes all rivals with j≤R inert. A block entirely inside the buffer has no distinct same-duration and same-depth word, since all tokens are at least 1. A block touching the suffix has starting depth j≥L−w and duration at most 3w+4log(n)/t: at most w buffer tokens plus the cyclic suffix cap.

For a physical same-duration replacement of length b after j fixed steps, common-endpoint inverse transport requires the difference of the two shifted carries to be divisible by 3^(j+b+1). Indeed the block endpoints are affine in z=3r+1, and transporting backwards through the common j-prefix multiplies the difference by a power of two and divides by 3^j; the final starting z values both equal 1 modulo 3. Each carry is nonnegative and at most 2^E(3^b−1)/2, where E is block duration. A nonzero difference therefore demands E>(j+1)θ+1. Our buffer makes this impossible for every block touching the suffix.

The surviving cylinder mass is at least c·2^(−L) λ^(n−L) (n−L)^(−3/2), up to the fixed CRT mass; the bare-slope mass supplies the matching exponential upper bound. Thus the base stays λ for o(n) physical block width and o(n) comparison depth simultaneously. This is not a pointwise orbit law. It does not cover unequal-duration replacements, or comparisons with a deeper rival than the current reference prefix.
