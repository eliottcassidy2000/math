# Exact multiplicity and chirality of optimal eight-mark carry clocks

2026-12-22. Our [maximum mean certificate](https://github.com/eliottcassidy2000/math/commit/4ad05c70f5b9cb529d48c46f3555b96f6d88be26) and the independent all-spacing entropy result of Kaczynski (https://github.com/eliottcassidy2000/math/commit/ab1e230ed89ca018a592590d8db0e6078906fc8e) give the optimal energy. This note recovers the named optimal carry words and shows a sharp change in their symmetry. The outcome is about the phase word, not the total number of digit tapes.

Use notation W=(1,3,6,4), B=(2,5), C=(2,4), F=(1,3,5,2,4), G=(1,2,4). Reflect any word by the bit-complement action c->7-c. Let gamma=mean log weight on W; delta(Cycle)=length*gamma−log(product of spectral radii).
Write b=delta(B)>0 and c=delta(C)>0. The only zero-deficit simple cycle is W. Besides B, the least-deficit cycles are C and its complement (3,5); their common deficit c. The only odd cycles of deficit <=delta(F)+b are F and its complement (2,5,3,6,4). Their deficit equals c+b/2 exactly, because their product weights are weight(C)*sqrt(weight(W)*weight(B)); the equality follows from rho_d=rho_(63-d). The smallest 3-cycle is G and its complement (3,6,5) with equal weights.

These are strict, exact integer comparisons: the earlier 10^-8-wide Perron brackets suffice to check all 186 simple cycles. If W product is bounded L_W,U_W, and cycles X,Y length x,y and products L_X,U_X,L_Y,U_Y (all scaled per edge by 10^8), delta(X)>delta(Y) is certified by L_W^x L_Y^4 > U_W^y U_X^4. Check this for every X excluding W,B,C and complement(C), with Y=C. For all odd X excluding F and mirror(F), compare to the combined cycle product F*B at length7. Also delta(3F)>delta(F)+b, and 133b<c<135b. Exact BigInt checks returned no exceptions; the last inequalities certify the 266/270 switch without scanning spacings.

## Complete named-word classification

Let K_h be the number of optimal cyclic carry words of length h with a named starting phase (not digit sequences). Then:
- h=1: K_h=8 (all constant carries).
- h divisible by 4: K_h=4 (W repeated, all four rotations).
- h=2 mod4, h<=266: K_h=2 (B repeated, two rotations).
- h=2 mod4, h>=270: K_h=2h.
- h odd >=3: K_h=2h.

For the last two lines, there are exactly TWO optimal necklaces, complements of one another, and each has full period h. More explicitly:
1. Even h>=270: repeat W and insert ONE excursion 4->2->4, or the complementary excursion 3->5->3. The extra two positions turn a four-multiple into h=2 mod4. Each excursion is located at a unique named site and the rotations are all distinct.
2. h=1 mod4, h>=5: take W repeated but replace one 3->6->4 by 3->5->2->4 (equivalently insert the F cycle). Its complement is the second necklace. This adds one slot to the 4-clock inherited from the full period.
3. h=3 mod4, h>=7: replace that path by 3->5->2->5->2->4, i.e. insert the one F excursion and one B loop at its special pair. The mirror again gives exactly one other necklace. 
4. h=3: the two 3-cycles G, complement(G).

Why exhaustive: every closed walk splits into simple cycles with exactly additive deficit. Since W and B have disjoint vertex sets, a nontrivial mix of them alone cannot be a single closed walk. In the even 2-mod4 case any non-W/B walk costs at least c, attained by one C seam attached to W. Strict comparisons force exactly that one seam above the threshold (and no B), or pure B below it. For odd length at least one odd cycle is required; three or more cost more than F+B. Any odd cycle other than F/mirror(F) costs strictly more than F+B, except the short h=3 case where F is too long and G is optimal. Thus every maximizing odd h>=5 has exactly one F/mirror(F) and otherwise W, plus one B when h=3 mod4. The cycle decompositions force the actual transition multiset: every ordinary W vertex has only its regular successor except the named junction, the unique C seam or F detour, and the inserted B loop lies on that detour. Hence there are no additional orderings beyond cyclic rotation. The special edge leaving/entering the detour occurs once (or for h3 use distinct vertices), so the primitive period is full h. Complement swaps the two necklaces; they are distinct because their special directed edges differ.

## Chirality transition

If reversal of the cyclic carry order is regarded as the geometric reflection, constant words and the two-phase B word are reflection-invariant up to rotation. All four-phase W words and every optimal defect word are chiral: their reversals are not even legal carry cycles. W contains the edge 4->1 whereas 1->4 is absent; every F/C defect word that contains W also keeps 4->1 (and in the complemented orientation uses 3->6, whose reverse 6->3 is absent). The F five-cycle and G three-cycle themselves contain 4->1, and complementary versions the corresponding forbidden reverse. Thus the entropy winner becomes chiral precisely whenever it ceases to be the homogeneous two-phase clock. This is a named carry version of the older topology/tournament symmetry distinction, not an identification by shared numerals.

The pi-specific exclusion remains entirely open.
