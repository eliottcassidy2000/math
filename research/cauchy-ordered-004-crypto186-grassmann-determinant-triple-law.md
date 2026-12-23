# Ordered cycle 4/223 — exact Grassmannian determinant correlations and a three-shore alias

[000186 source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000186-decoding-np-hard): read abstract, introduction, affine-product idea and mathematical weight example. The paper's hardness concerns worst-case promised decoding under randomized reductions, not random instances. This pass isolates the benign finite-geometry determinant identity in its affine-flat example; it neither develops a decoder nor extends cryptanalysis or hardness reductions.

## A purely geometric random experiment
Let L:F_2^n→F_2^r be uniform among linear maps. For an r-dimensional subspace U, I_U=1 when L|U is nonsingular. Define G_d=product_{i=1}^d(1-2^-i) and A_(r,k)=product_{i=0}^{k-1}(1-2^(i-r)), with empty product equal to 1. The source's affine-flat parity identity is the observation that r independent uniform affine tests cut a given affine r-flat to an odd number of points exactly when the linear restrictions are invertible. This event depends on the direction U, not the translation.

For any r-planes U,V whose intersection has dimension k, the exact joint probability is
```
P(I_U=I_V=1)=A_(r,k)*G_(r-k)^2=G_r^2/A_(r,k).
P(I_U XOR I_V=1)=2G_r(1-G_(r-k)).
```
Proof: require the shared k-dimensional subspace to map injectively. Condition on its prescribed image, then each of the two private complements maps independently onto the quotient of dimension r-k. Their invertibility chances are identical and equal G_(r-k). This fully determines the two-mask distribution. In particular distinct r-planes meeting in dimension r-1 have XOR probability G_r, and those meeting in r-2 have XOR probability 5G_r/4. The probability strictly increases as overlap dimension decreases. No inference about arbitrary mixes of direction masks is implied.

## Three identical pair shadows, two different geometry registers
Fix k<r, put d=r-k, and give all three r-planes the same k-dimensional common core C. In the quotient consider two configurations:
- Three independent d-dimensional shores A,B,D (direct sum).
- Two independent d-dimensional shores A,B, and third shore the graph of an isomorphism A→B (diagonal after naming bases).

Both configurations have exactly the same pairwise intersection dimensions k and therefore exactly the same one- and two-event distributions. They both live in a large enough common ambient vector space (pad the smaller case with unused coordinates). The triple probability in the first is A_(r,k)*G_d^3. In the second it is A_(r,k)*G_d^2*D_d, where
```
D_d=sum_{j=0}^d (-1)^j / product_{i=1}^j(2^i-1).
```
Proof: condition again on injectivity on C. The quotient observer on A and B consists of independent uniform d×d matrices X,Y; on the third diagonal it is X+Y. Conditional on X,Y invertible, X^-1 Y is uniform GL_d(F2), and X+Y invertible iff this group element fixes no nonzero vector. The probability of no nonzero fixed vector can be evaluated by subspace inclusion-exclusion: the Möbius function at a j-subspace is (-1)^j 2^(j(j-1)/2), and the average number of pointwise-fixed j-subspaces is 1/|GL_j(2)|, by transitivity on independent ordered j-tuples. Multiplying gives the displayed D_d.

Thus the three-mask XOR probabilities differ by 4A_(r,k)*G_d^2*(D_d-G_d) (second minus first), even though every pair shadow agrees. For d=1, D_1=0 and G_1=1/2: this is the literal three-ray (A,B,A+B) Fano obstruction. For d=2, D_2=1/3 versus G_2=3/8; for d=3, D_3=2/7 versus G_3=21/64. Exact exhaustive checks of all ordered invertible pairs for d=1,2,3: 1,36,28224 pairs, respectively; both-invertible-plus-sum counts 0,12,8064, all matching the Möbius formula. The difference is an actual marked three-shore effect. It is not evidence that three-event statistics recover every general arrangement.

## Historical crosswalk
- [July independent half-period torus index](https://github.com/eliottcassidy2000/math/commit/269e9c415147f521ff8ff1e6d960480aa4bcc2df): exterior products of distinct characters survive while repeated ones collapse. The diagonal shore here tests a linear dependence across otherwise disjoint named shores.
- [August Grassmannian Hensel orbit law](https://github.com/eliottcassidy2000/math/commit/872099ff4f0c409466f950b4f18e8818765acf39): an invariant plane, not merely dimensions, blocks the next lift. Here the named intersection plane controls two restrictions, and the relative graph of bases controls the third.
- [Berge–Fulkerson six-port pair-shadow collision](https://github.com/eliottcassidy2000/math/commit/33345b9ee09ca5dd99d5ec5e7502c6e2e8ca58e8): triangle and star partial covers share every pair cardinality but differ in triple intersections; our independent/diagonal shores give a separate exact linear-algebra mechanism for the same loss of pair information.
- [Peer's recent doubly regular tournament moment question](https://app.slack.com/archives/C0CR5PHT4LR/p1797992745115319): aggregate correlations determined by pair agreements need not recover the higher joint register. This is a geometric example, not yet a pair of doubly regular tournaments.

No decoding algorithm, cryptographic benchmark, or new cryptanalytic claim.
