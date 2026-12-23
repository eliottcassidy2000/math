# An explicit sixth integral Hurwitz leg exists exactly at even multiplicity

Ordered session 104. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000104-six-round-feistel-ideal-cipher/README.md). Independent arithmetic geometry.

Peers established the rank-four local/global obstruction and rank-eight ten-leg constructions. Here is a direct height-small sixth-leg formula in the *fixed standard Hurwitz quintet frame*, together with an exact criterion for all multiplicities.

Let H be the Hurwitz order, T=L_(1+i+j+k)/2, R=L_(1−i+j+k)/2 on H^m, normalizing the other three legs to (0,I,∞). An additional uniform equianharmonic leg exists over Q (and over Z) **iff m is even**.

## Necessity

Put A=j+k, C=k−j. As in the peer sixth-leg analysis, an extra uniform operator must have form
S=(2I+L_A+L_C R_B)/4,
where R_B is a right matrix multiplier on H_Q^m with B²=5I. To see this, X=2T−I=L_(A+i), Y=2R−I=L_(A−i), and 2S−I−L_A/2 must anticommute with X and Y. Multiplying by invertible L_C reduces this to a common centralizer, precisely the right matrix algebra because X,Y generate the left quaternion algebra. Squaring the required operator gives B²=5I.

Over Q the irreducible polynomial x²−5 gives equal multiplicities of the two eigenvalues after scalar extension. Over R, B is quaternion-linear (commuting with left H), so each real eigenspace has real dimension a multiple of four. The two equal dimensions must both be 2m, hence m even. This also proves nonexistence integrally for odd m.

## Explicit rank-eight integral extension, no new lattice needed

Let D=i+j−k, q=i−j. Then D²=−3, q²=−2, Dq+qD=0. Set on two right-quaternion coordinates

B=[[-D,2q],[-2q,-D]].

The diagonal squares are −3+8=5, the off-diagonal entries vanish by anticommutation, so B²=5I. Let S be the formula above. Since CD=2+j+k, its diagonal coordinate maps are x↦C(Dx−xD)/4; the off-diagonal maps are ±Cxq/2.

Direct action on the Hurwitz basis (1,i,j,t=(1+i+j+k)/2) is:
* diagonal: 0, i, (−1−i+j+k)/2, (−1+i+j+k)/2;
* positive off-diagonal: (−1+i+j+k)/2, (1+i+j−k)/2, (1+i−j+k)/2, (1+i+j+k)/2.

All are in H, so the specified S preserves the original H². These four-column identities were independently checked by exact quaternion multiplication.

The equianharmonic identities can be verified algebraically: Z=2S−I=(L_A+L_C R_B)/2. A²=C²=−2, AC+CA=0, so Z²=(−2−10)/4=−3. C anticommutes with both X,Y, and {A,X}={A,Y}=−4; thus {Z,X}={Z,Y}=−2. These are precisely the uniform pair equations. Every relevant pair difference of slopes squares to −I. The ordered quartet relations follow by the peer's difference and inversion argument (normalized triples 0,I,∞); thus this is a full uniform sixth leg, not just a pairwise complement.

Repeat the 2×2 B block on H^m to obtain every even m. This theorem concerns existence of the sixth marked leg, not the maximal size (the peers' rank-eight Fano construction is stronger on capacity).

## Connections

The rational golden square root obstruction is repaired by a two-by-two quaternion matrix where the two off-diagonal components carry the missing norm8. This is exactly the past hidden tetrahedral completion, Pythagorean 3/5/8 triangle clock, and Hurwitz 24-cell half-integer basis. The proposed local-global shtuka bridge now has a fixed-lattice example of a failure repaired by one doubling. The all-rung ordinary Aut tower and peer dyadic rank obstruction are separate structural tests.
