# The exact associator defect of three binary rank filtrations

Start from the [source trace of valid_sum](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5a49559f2531f2e6a8e89ebb06c6efa9a1d504ca/research/heraclitus-sum-filtration-joint-rank-and-sharp-left-hull.md): the original binary sum is the left hull of the join of X(s)∩Y(t−s). Here work on a finite-dimensional vector space, so no left-hull issue remains. This is a test of extending the binary operation, not a claim that the original Lean asserts associativity.

Let A,B,C be the upper subspaces of binary flags with weights a,b,c, respectively (weight 0 below), where 0<a≤b≤c. Put

    δ = dim((A+B)∩C) − dim((A∩C)+(B∩C)).

It is symmetric in the three flags by the dimension formula. The standard [three-subspace decomposition](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1935-14.pdf#page=2) splits the triple into Boolean lines and δ diamond planes, each carrying three distinct lines. Indeed each Boolean summand contributes zero to δ and each diamond contributes one. One permutation-invariant way to retain the missing rank is to keep the dimension of the full three-way join alongside intersection ranks.

On Boolean lines both brackets and the direct, unbracketed three-way join have the obvious subset-sum weight. On each diamond the three profiles of weights are exactly:

    (A*B)*C:  {b, a+c}
    A*(B*C):  {c, a+b}
    direct:   {b, c}.

For the first bracket A*B has full-plane weight a and extra level b on B (when a=b the extra level is zero). In the frame B,C, the weight a belongs to C, where it adds c; B keeps b. For b<c, the second bracket similarly takes the frame C,A, so A gains b. For b=c the B*C filtration is constant b across the plane and adds a to A. For the direct join no vector belongs to two upper lines, and the two biggest weights already span the plane at the smaller of those two levels.

Consequences (unnormalized rank):
* The integrated absolute difference of the two bracketed tail ranks is exactly 2δ·min(a,c−b). On each diamond the largest weights differ by min(a,c−b) and totals coincide, so the two unit-rank disagreement intervals have that same length. Boolean contributions cancel.
* Direct convolution instead loses δa in first moment against either bracket.
* When b=c, the two bracketed *scalar* profiles always agree, regardless of δ. But on each diamond the weight-(a+b) line is C in the first bracket and A in the second. Therefore the two actual lattice-valued filtrations agree at every level iff δ=0, even in the equal-rank case. This is a concrete hidden comparison that additional scalar precision cannot fix.

For a rank-indistinguishable input example take three lines in a three-dimensional space. Their intersections have the same dimensions whether coplanar or independent. The three-way span has dimension 2 or 3, respectively, and the marked associator detects exactly the difference. In the coplanar case at a=b=c=1 it remembers which line won, even though both weighted spectra are {1,2} on the active plane.

The elementary diamond test was checked at all 364 integer choices 1≤a≤b≤c≤12 by directly enumerating the threshold joins over the subspace lattice of F₂². This supplies a finite comparison datum to preserve; it does not construct a natural cross-prime associator.
