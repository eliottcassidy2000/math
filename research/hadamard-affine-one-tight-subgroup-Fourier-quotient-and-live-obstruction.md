# One tight omitted subgroup forces all three other shores into the same quotient

Extend [our two-subgroup sharp omission classification](https://github.com/eliottcassidy2000/math/blob/5811161b3f69c6204196d18bc36a0060921d3c55/research/hadamard-affine-prime-power-extremal-subspace-omission-caps.md) and [Cauchy's last-line obstruction for two tight shores](https://github.com/eliottcassidy2000/math/blob/bdfbddf7630119007bb899f1b3ca2320eb92ac4d/research/cauchy-affine-prime-power-coset-omissions-last-line-erasure-obstruction.md). In the four-direction setting x,y,y-x,y-lambda*x, let A=H be a lambda-stable additive subgroup of size h, and assume total omissions q+h with no triple concurrence. We DO NOT assume B=H or even that any other class is tight.

**Theorem 1.** B,C,D are necessarily unions of H-cosets. Their quotient images partition V=F_q/H, and the single remaining constraint is

    (1-lambda) Bbar + lambda Cbar is disjoint from Dbar.

Conversely every such quotient partition gives a saturated omitted total q+h.

Proof: on each omitted x-line with x=t in H, the label sets B,C+t,D+lambda*t are disjoint and sum in size to q, so form an exact partition of F_q. At t=0 this gives 1_B+1_C+1_D=1. Take additive Fourier transforms. For any character chi nontrivial on H and any t in H,

    Bhat(chi)+chi(t) Chat(chi)+chi(lambda*t) Dhat(chi)=0

(up to reversing all character signs, irrelevant). The three characters on H 1,chi|H,chi(lambda*.)|H are pairwise distinct: lambda and lambda-1 act invertibly on H. By literal character orthogonality each coefficient is zero. Thus all nontrivial-on-H Fourier modes vanish for B,C,D, proving H-translation invariance. On the quotient Abar={0}, and the first three triple tests are exactly disjointness of the partition; only the last one remains. Conversely invariance and this constraint imply the four triple tests. This proves the reduction without imposing any equality on the other min-shore size.

## Nested subspace consequence

If in addition B is a larger lambda-stable subgroup K containing H, then C,D partition F_q minus K and the last constraint D disjoint lambda C + K forces lambda C+K subset C (since this set is disjoint K and D). Equality of finite cardinalities gives lambda C=C and C+K=C. Thus C,D are unions of lambda-invariant K-cosets. All selected vertical lines with labels in K minus H are redundant: for x in K, the three omitted-shore comparison labels y,y-x,y-lambda*x are in the same K-coset and lie in exactly one of B,C,D. Removing these selected vertical lines replaces A=H by A=K and gives the two-tight-subgroup saturated subcover, so Cauchy's last-line lower bound applies to any strategy that contains this subcover.

## Prime quotient: unique tight direction cannot evade the last-line obstruction

Suppose V has order p prime, lambda in F_p\{0,1}, and use Gauss's [all-prime cap theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797919422204549) (no omitted total p+2 with all four sizes>=2, no triple). Let every quotient omission set be nonempty. The quotient omitted total is p+1 and Abar={0}. The quotient double cover is necessarily inclusion-minimal:

- If making a selected line omitted leaves any omitted class with size1, then the line incidence bound total<=p+min size=p+1 prohibits it.
- Otherwise every class has size>=2 and total p+2, prohibited by Gauss.

Every selected quotient line therefore has at least one point of coverage exactly2. The pullback selected bank in F_q has exactly (3p-1)h=3q-h lines. Along any actual selected line the quotient projection onto its quotient line is onto with fibers of size h (x or y parameter on that physical line). Hence at least h actual tight points lie on it. Erasing the last queried physical line of this subcover requires at least h new successful lines to replace its h missing contributions: each distinct line intersects it in at most one point, and prior extra lines can pay at most one point each. Even allowing prior extras, total successes at least (3q-h)-1+h=3q-1. This extends the two-tight-shore obstruction to all saturated subgroup clean covers with prime quotient, including genuine unique-tight-direction cases.

## Literal example and tests

Unique-tight quotient covers exist, so the added step is necessary. Over F_11, lambda=3 take

    Abar={0}, Bbar={0,1}, Cbar={2,4,5,6,7,8,10}, Dbar={3,9}.

The last mixed sum is disjoint from Dbar by direct replay, and the omitted counts are (1,2,7,2). The 32 selected quotient lines have respectively 2,3 or 4 tight points each (direct incidence); no redundant line. Inflating into a codimension-one F_11 quotient yields a clean cover of 3q-h with only one tight class but the same online lower obstruction, in this example even more tight points than h.

Independently enumerated all normalized partitions B,C,D in prime quotients p=5,7,11,13 for all slopes. With B containing0 and B,C,D all of size>=2, p=11 has valid cases for slopes 3,4,5,7,8,9 (10,10,35,10,10,35 respectively), while none were found at the other three orders. This is just a finite unique-tight example census, not a classification of all such partitions.

## Three fresh archived routes

- [Tight physical Fourier sensor ranks by stabilizer cosets](https://github.com/eliottcassidy2000/math/commit/1d31a5a920eea561757c4c10b8c85bd157dce49f) is the literal harmonic mechanism: missing Fourier directions force coset saturation, not merely periodic counts.
- [Rainbow pentagon leaves for extremal progression clocks](https://github.com/eliottcassidy2000/math/commit/9af02ec8077156eb1944b99daca203e0b9767a4a) motivates the three-color forbidden mixed progression in the quotient.
- [Mersenne rainbow swap progression repair distance](https://github.com/eliottcassidy2000/math/commit/7bbba9d415ad11af52d10bfa9a0620d60f96d236) distinguishes quotient color legality from the number of physical edges needed to restore a marked deficit.

General nonprime-field live cost remains open outside these identified subcovers. The result is a sharper obstruction on the actual chronology, not just another clean-cover counterexample.
