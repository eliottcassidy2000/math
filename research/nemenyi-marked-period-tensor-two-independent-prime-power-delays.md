# One marked loop fixes the gauge; two independent delays remain

The [eleven real Neményi descent signatures](https://github.com/eliottcassidy2000/math/blob/e669c43e18f55e50e88f7bf5230c13bd16deaf96/research/nemenyi-complete-descent-signatures-and-pentagon-ports.md) distinguish pressure, rotation and translation. This note asks the separate arithmetic-tensor question suggested by the [registered tournament product](https://github.com/eliottcassidy2000/math/blob/ab014b69067e413f5c763086cc79a491d05b814c/05-knowledge/results/ramanujan_two_tiling_matrix_product_intrinsic_tournament_frame_20261212.md): if the *same named periods* are retained over a DVR, which apparent return classes survive at each precision? The result is an algebraic model of the archived equations, not a p-adic constitutive law.

Take R=Z_p and S=R[i] with i²=−1 and its conjugation, even when this algebra is split or ramified. Use coefficient valuations v(x+iy)=min(v(x),v(y)). Take μ,λ∈R^×. Write I,J,K as marked vectors over S, with a reference loop 0 such that J_0 is a unit in S. Define

    t=I_0/J_0,
    E=I−tJ,
    W=μ conjugate(J),
    V=λ(K−tI)−μt conjugate(I).

Choose a real coordinate e of W_0 that is a unit, put η=V_e/W_e, and define L=V−ηW, with V_e,W_e understood as real R coordinates. This is possible because a unit in S cannot have both coefficients divisible by p. Put r=min v(E), s=min v(L), allowing infinity for the all-zero vector.

At precision N the marked **rotation** and **full displacement** parameter modules are respectively

    R/p^N ⊕ R/p^N ⊕ R/p^min(N,r),
    R/p^N ⊕ R/p^min(N,r,s).

Here the first free coordinate is the pressure anchor in both, the second in rotation is c, and the last cyclic module is embedded on the a coordinate by multiplication by p^max(N−r,0) or p^max(N−min(r,s),0), respectively. A quotient of length zero means the zero channel. The embeddings retain the marks needed for reduction maps.

**Proof.** The reference rotation row forces conj(b)=−at. Every other row then reads aE. The translation contraction, retaining the same reference and substitution, is aV+cW. Its chosen real coordinate gives c=−ηa and the remaining reads are aL. The simultaneous tests reduce to exact scalar annihilator ideals. Changing the chosen unit coordinate of W cannot change s: it computes the divisibility of the class of V in the free quotient S^loops/RW. Divisibility in a quotient does not require discarding the named representative used in the elimination.

On a channel with cutoff d, reduction from N+u to N multiplies the normalized a-coordinate by p^[max(N+u−d,0)−max(N−d,0)], then reduces in R/p^min(N,d). This is read directly from the marked embedding. Thus even when the cyclic group has stabilized in size, the precision transition is multiplication by p^u, not the identity. The literal map matters, not just the two invariant-factor lists.

## Both delays can be independently prescribed while pressure stays identical

For any prescribed r,s≥0, use three marked loops and set

    J=(1,0,0), I=(0,i p^r,0), K=(0,0,p^s).
    μ=1, λ=p+1.

Pressure reads only the real b component for every r,s, even before reduction. The reference loop fixes conj(b)=0 in rotation and c=0 in full displacement. The second loop detects p^r a in the imaginary rotation read, and the third detects (p+1)p^s a in the translation read. Thus both channels have arbitrary independently prescribed depths; the ultimate disappearance is governed by their minimum. The real coefficients correspond formally to α=p, β=2 in the old formula. The period tuple is also a valid complex tuple in the analytic realization by residues, but the congruence argument is an algebraic comparison of its marked coefficients.

This gives a tournament realization without assuming new geometric transport. Use the three triangles in a rooted star basis of K₄ as the named loops. Put the required periods on their three nonstar chords and zero on the tree, orienting a reversed traverse with the opposite sign. Orient the complete graph as a tournament in any chosen way. Both transports compose associatively along their ordered paths, so all five bracketings of a four-transfer word agree. The pressure tensor is identical between these examples; the prime-power losses on its two omitted registers are not. Neither taking the five brackets nor summing unregistered edge data recreates the missing reads.

Archive links: [the original pressure pentagon](https://github.com/eliottcassidy2000/math/blob/d2e9a3d16322a92b20925a93ad63de4401e46233/research/nemenyi-mac-lane-global-pressure-monodromy.md) supplies the actual ordered transport; [the three analytic period tests](https://github.com/eliottcassidy2000/math/blob/9317bf96866c71214e4629f78230f3f4ec2e1e6c/research/nemenyi-pressure-rotation-displacement-three-descent-tests.md) supply the exponent-free formulas; [the prime-power braid return](https://github.com/eliottcassidy2000/abstract-structures/blob/f87fa7147d57e55438bf08c863e5f1fedcbbbef8/research/braid-endpoint-fiber-exact-prime-power-return.md) is a complementary endpoint fiber with a hidden digit; and [relative Smith delay after marked pair exchanges](https://github.com/eliottcassidy2000/math/blob/bd8daaba32eae7f0fe5eb20e9358793cad4d6a6a/research/marked-overlap-exact-relative-smith-delay-after-local-exchanges.md) motivates eliminating the common reference before assigning a delay to the remaining period.
