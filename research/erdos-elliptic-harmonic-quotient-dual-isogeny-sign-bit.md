# A rational 2-isogeny reads the nonsplit harmonic sign-swap bit

Let q≡3 mod 4 have characteristic greater than 3, let E: y²=x³+Ax with A nonzero, and for each rational T let B_T be the branch divisor of the quotient by P ↦ T−P. [Hardy's dihedral classification](https://github.com/eliottcassidy2000/math/blob/307aa451d3244c2b33abc34616761621fd115cd5/research/hardy-elliptic-nonsplit-harmonic-twist-centralizer.md) distinguishes sign-swapping and nonswapping harmonic presentations even at the same Frobenius splitting type. For this named family the answer can be read on the original curve, without factoring the quartic:

- If E has only one nonzero rational two-torsion point, every T gives a sign swap.
- If E has full rational two-torsion, there is a sign swap exactly for T in the image of the rational dual 2-isogeny E' → E, with E': y²=x³−4Ax. For affine T with nonzero x this is exactly the one-bit test **x(T) is square**. The origin gives a swap, and (0,0) does not.

Thus on each full-two-torsion curve exactly half the choices of quotient center admit a swap. On each partial-two-torsion curve all do. This is about quotient centers and the finite-field tournament fiber sign, not about ECDLP or rational rank.

## The two-torsion torsor and the named central point

Write K=(0,0). The branch marks are the images of the four halves of T. Choose one half Q, so that the marks are labeled by E[2] using Q+v. Frobenius on labels is the affine map v↦Mv+b, where M is its action on E[2] and b=Frob(Q)−Q. The harmonic symmetry group on these labels consists of the translations and their compositions with i, where i has order four as an elliptic automorphism but acts on E[2] as the nontrivial transvection fixing K. For q≡3 mod 4 the translations preserve the fiber sign, and the complementary coset swaps it, as in the cited dihedral criterion.

When E[2] is not rational, Frobenius on it fixes K and swaps the other two points, hence has linear part i on E[2]. Its label permutation itself then belongs to the sign-swapping coset and commutes with Frobenius. This gives a rational sign-swapping projectivity. When E[2] is rational, Frobenius on the marks is translation by b. A projectivity whose linear part is i commutes with this translation iff i(b)=b, or b∈{0,K}. In particular b=0 is the split branch case, b=K is the sign-swapping 2+2 case, and the other two b values are the nonswapping 2+2 cases.

Let φ:E→E' be the quotient by {0,K}; its dual satisfies φhat φ=[2]. The condition b∈{0,K} is exactly that φ(Q) be rational, which is equivalent to T being in φhat(E'(Fq)). Conversely any rational preimage lifts along φ to a half Q of T with Frobenius difference in ker φ. This shows why the central double transposition is distinguished by a named 2-isogeny rather than by the branch cycle lengths.

## One square mark instead of a quartic

On the affine locus with X≠0, the dual map from E' has x-coordinate Y²/(4X²), hence any nonzero x in its image is a square. Conversely if T=(u²,y) with u≠0, a preimage has X satisfying X²−4u²X−4A=0. Its roots 2u²±2y/u are rational and nonzero. Taking Y=±2uX satisfies the equation of E' and gives either T or −T; choose the sign giving T. A preimage of (0,0) must have Y=0 and X≠0 with X²=4A, so it exists iff A is square. In the full-two-torsion regime −A is square and A is nonsquare. The image size is half of #E(Fq) because the two isogenous curves have equal point count and the rational kernel of the dual has order two.

For Hardy's two F7 examples on A=−1, T=(0,0) therefore gives no sign swap, whereas T=(4,2) passes the square test. This recovers the distinction directly from the point mark.
