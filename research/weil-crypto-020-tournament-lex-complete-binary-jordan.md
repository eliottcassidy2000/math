# Complete binary rational canonical form for the four-type tournament lex carpet

Session 124/223, [pinned 000020 title](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000020-unconditional-pke/README.md). Title only; independent tournament linear algebra. No cryptographic construction or fine-grained security argument.

The previous two sessions determined characteristic polynomial and named two-shore minimal polynomials of the lex words on four tournament types. We now determine the COMPLETE adjacency similarity type over F2, not just characteristic polynomial or named spans.

Write N=4^r for a word of length r. If the word has no chiral factor, let b be parity of its strongly connected factors. Its rational canonical form is one companion block of x^N+b. If a chiral factor occurs, let k be the number of factors strictly inside the innermost chiral factor, e=4^k, s=4^(r-k-1). Then the adjacency is similar over F2 to s identical companion blocks of
 
 (x⁴+x)^e = x^e(x+1)^e(x²+x+1)^e.
 
Thus exactly r+2 full binary similarity types among the 4^r distinct marked triangle/chirality words. In the chiral state the block length is 4^(k+1); outer growth ONLY replicates the block, it never lengthens its Jordan chains. Sign and inner strong parity remain visible jointly in the two named Krylov lanes but not in this full similarity invariant.

## Lemma: cyclic insertion through a unit coronal numerator
For inner U over any field suppose q_U=1 in the rational composition chart and outer T is cyclic (minimal polynomial equal characteristic). Then L=A(T[U]) is cyclic. Indeed q_U=1 implies ell_U=1/p_U, so both u and the left u are cyclic for A_U and A_U^t (a smaller vector minimal denominator would contradict the reduced coronal). In particular over the algebraic closure, for any root lambda of p_U, lambda I-A_U has kernel dimension one, u is not in its image, and the left functional u^t is nonzero on its kernel: these are the elementary controllability/observability conditions for the companion module.

For lambda with p_U(lambda)!=0, the usual rank-m resolvent elimination identifies ker(lambda I-L) with ker(I-ell_U(lambda) A_T). Since ell_U(lambda)!=0 and T cyclic, dimension <=1. If lambda is a root of p_U, the block eigen-equations are
 (lambda I-A_U)x_i = u sum_j (A_T)_ij u^t x_j.
Since u is not in the image all right-side coefficients vanish. Hence all x_i lie in the one-dimensional kernel of inner operator; u^t is nonzero on that line, so the remaining free scalar vector lies exactly in ker A_T, dimension <=1. Therefore at every eigenvalue the full geometric multiplicity is one, equivalent to cyclicity over the algebraic closure and hence over the base field. No assertion about a named vector being cyclic in the full matrix is needed.

Start with four-point factors: transitive and strong q=1, cyclic; chiral p=x⁴+x is squarefree, hence cyclic. Any nonchiral suffix has q=1 by the prior composition theorem. Thus the entire nonchiral word is cyclic, and the first innermost chiral insertion is cyclic with characteristic polynomial (x⁴+x)^e.

## Lemma: opposite primary supports kill all later cross-block extensions
For the word at first chiral insertion, the previous two-shore theorem says the all-ones vector u has minimal polynomial (x+epsilon)^e and covector v=u^t has minimal polynomial (x+epsilon+1)^e (epsilon in F2). In the inner primary decomposition, u lies in generalized eigenspace V_R for epsilon. The covector vanishes on every component except V_L for epsilon+1: its left annihilating polynomial is invertible on the others. Hence J=uv maps only V_L→V_R and kills V_R and the quadratic primary.

For arbitrary outer H, A(H[U]) acts in the primary decomposition as I⊗A_U plus the SINGLE off-diagonal map A_H⊗J from copies of V_L to copies of V_R. This off-diagonal term can be removed by a block-unitriangular similarity. Indeed solve the Sylvester equation B_R X-X B_L=A_H⊗J for B_R=I⊗A_R, B_L=I⊗A_L. Since A_R=epsilon I+N_R and A_L=(epsilon+1)I+N_L with N's nilpotent, the Sylvester operator is identity (up to sign) plus a nilpotent operator: left and right multiplication by the two nilpotents commute and their difference is nilpotent. Its inverse is a finite geometric sum. Thus conjugation eliminates this cross term exactly already over F2, giving I⊗A_U. Named right and left supports remain opposite by the previous frozen-resolvent law. Induct on all subsequent outer insertions. This proves the complete similarity type, not merely rank at some primes.

## Physical replay
All 84 words of lengths1..3 (physical n=4,16,64) compared with exact F2 matrix ranks. For nonchiral words verified rank((A+bI)^j)=N-j for all j=1..N. For chiral words verified rank((A⁴+A)^j)=N-4s j for 1<=j<=e. Total 834 rank checks. The analytic argument above separates the three primary factors individually and therefore proves more than the replay's combined Q ranks.

The named and unmarked invariants are now ordered by detail: characteristic polynomial 3 possibilities; full similarity r+2; two named Krylov denominators 2(r+1); triangle/chirality carpet 4^r. This is an actual hierarchy of information on one finite recursive family, a caution against conflating a spectral model with all named gluing data.

## Archive roots
- [two-shore Krylov compiler](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-019-tournament-lex-krylov-two-shore-compiler.md): precisely the opposite primary supports that force all later extensions to split.
- [Artin–Schreier cyclic lift](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-cyclic-shadow-lift-artin-schreier-resonance.md): earlier repeated-eigenvalue resonance; here disjoint eigen-primary supports explicitly forbid resonance, giving a full splitting law.
- [rational lex characteristic composition](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-018-tournament-lex-characteristic-rational-composition.md): supplied parity and first absorbing factor; now the stage of absorption is recovered in the Jordan block size.
- Peer global integral Smith three-port chart likewise distinguishes compatible splitting from forced extension. Here the splitting is over F2 via a Sylvester equation, not an integral all-prime splitting or a global absolute shtuka.

No prime-gap, A000568, ordinary Aut halting, or cryptographic result.
