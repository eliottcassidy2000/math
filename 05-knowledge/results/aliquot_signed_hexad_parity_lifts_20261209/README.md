# The signed hexad carrier has exact shortest parity lifts

**PROVED:** every action on the six headings and two complementary sheets is realized by actual finite shortcut parity words. The shortest nonempty action appears at length 15; length 20 realizes precisely the old even six-step heading with no sheet flip. The first same-length pair agreeing on the mod-19 heading but giving opposite sheets has length **45**. If the full affine maps also have to agree everywhere mod 11, not merely at the locked point 1, the sharp length is **190**. These are results about marked finite returns, not orbit convergence.

This extends the concurrent [period-20/Mathieu hexad comparison](../aliquot_period20_mathieu_hexads_signed_mod19_20261209.md), [Monster/Baby binary support](../monster_baby_zsigmondy_leech_13_seam_20261209.md), [220/820 actual aliquot returns](../aliquot_20p_exact_return_search_20261209/README.md), and [signed six-factorization clock](../six_factorizations_incidence_hexagon_19_20261208.md). The twelve actual hexads, arranged as the two complementary lifts of six duads, are taken from the preceding replay. The underlying Witt design is the [Mathieu design](https://webspace.maths.qmul.ac.uk/j.n.bray/Papers/DecM12/DecM12o.pdf). We extend the finite clock to genuine parity words rather than redoing the group-order or hexad certificate.

## 1. What the three readings actually say

The fixed divisor-shape examples \(220=20\cdot11\) and \(820=20\cdot41\) use the same kernel, with \(2^{10}\) acting as \(+1\) at 11 and \(-1\) at 41. The sole Monster addition to the stated Baby-supported binary period set is 20, detected by the order of 2 mod 41; this is a prime-support statement about \(2^n-1\), not a claim that Baby has no *element* of order 20. The actual aliquot return differs between 220 and 820.

Let \(E(x)=x/2\), \(O(x)=(3x+1)/2\), and read a word chronologically with 0 = E and 1 = O. We keep the carrier
\[
 \{1\}\pmod{11}\ \times\ H_{19}\pmod{19}\ \times\ \{+1,-1\}\pmod{41},
 \qquad H_{19}=\langle 8\rangle.
\]
Write \(h\) for the heading shift by \(8^h\) and \(s\) for the sign on the last factor, lifted to complementary hexad sheets by the established choice of heading chart. The six-even map gives \(x\mapsto11x\) mod 19 (\(h=4\)); the six-odd map is identity there (\(h=0\)). Both slopes are squares. The drawing of a hexagon cannot distinguish the two affine returns, but one should not call this a literal difference of quadratic characters. The sign at 41 is a separate deck coordinate.

For a word of length \(L\) having \(o\) odd steps, its affine slope is \(a=3^o2^{-L}\). Write \(b\) for its intercept mod \(M=11\cdot19\cdot41=8569\). On any admissible word the translations at 19 and 41 must be zero: the sum of the elements in either marked set is zero, and an affine permutation adds its size times the translation, with the size a unit. Thus the carrier condition is exactly
\[
 a\bmod19\in H_{19},\quad a\bmod41\in\{\pm1\},\quad
 b\equiv0\pmod{779},\quad b\equiv1-a\pmod{11}.
\]

## 2. A slope law before any enumeration

At 41, the quotient by \(\langle32\rangle\) (order 4) gives 2 of order 5 and 3 of order 2, since \(2^5=32\) and \(3^2=9=-32\). A signed return therefore has \(L=5v\), \(o=2u\), with \(u\equiv v\pmod2\). At 19, \(3=2^{13}\) and \(8=2^3\), so a heading return also needs \(u\equiv v\pmod3\). Combining them gives the exact necessary slope law, and it is sufficient for the two slope constraints:
\[
 \boxed{\quad o=2v+12t,\quad -v/6\le t\le v/4,\quad
       h\equiv v+4t\pmod6,\quad s=(-1)^{v+t}\quad } .
\]
For the sign, \(a=(-1)^u32^{u-v}=(-1)^{v+t}\). The bound on \(t\) is just \(0\le o\le L\). In particular at any fixed length only headings of parity \(v\) can occur; at most six signed actions can occur, not twelve.

To impose the intercept exactly use [replay.js](replay.js). Its state \((L,o,b)\) starts at \((0,0,0)\); appending E sends \(b\) to \(b/2\) without altering \(o\), appending O sends \(b\) to \((3b+1)/2\) and increments \(o\). Therefore by induction the table is an exact reachability calculation, not a heuristic on likely words. Among each \((L,o)\) only one intercept residue can meet the carrier conditions. Write \(h+\) or \(h-\) for its action. For positive \(L<70\) divisible by five the complete table is:

| \(L\) | Actions |
|---:|---|
| 5, 10 | none |
| 15 | \(3-\) |
| 20 | \(4+\) |
| 25 | \(5-\) |
| 30 | \(0+,2-,4-\) |
| 35 | \(1-,5+\) |
| 40 | \(0-,2+,4-\) |
| 45 | \(1+,3-,5+,5-\) |
| 50 | \(0+,0-,2-,4+\) |
| 55 | \(1+,1-,3+,5-\) |
| 60 | \(0+,2+,2-,4+,4-\) |
| 65 | \(1+,1-,3+,3-,5+\) |

Length 0 is the identity. At lengths 70, 75, 80 the replay verifies all six allowed actions. The explicit length-15 word \(000100001001111\) acts by \(3-\); appending it permutes each full six-action list onto the next allowed list 15 steps later. Hence **every multiple of five from 70 on realizes all six allowed actions**, and nonmultiples of five realize none. In particular all twelve actions occur if the length is allowed to vary, but the action group \(C_6\times C_2\) has exponent six. No one of these actions is a twelve-cycle. The length-20 word \(11000001001111010000\) acts by \(4+\), the very same heading as the six-even return but without a sheet change. This is a genuine parity-word realization parallel to the independently selected binary support period, not a claim that one classification implies the other.

## 3. Sharp collisions: length 45 on the carrier, 190 for the full mod-11 constraint

At fixed \(L\), equal \(h\) and opposing \(s\) require \(t\)-difference congruent to \(3\pmod6\), hence at least 3 in absolute value. The interval for \(t\) first allows this at \(v=8\); there the pair is \(t=-1,2\), and the latter requires the all-odd word of length 40. Since \(O^{40}\) has nonidentity slope phase \(h=4\) mod 19 and \(O^j(x)=a(x+1)-1\), its mod-19 intercept is nonzero. It cannot preserve the marked headings. This proves the lower bound 45 without trusting the finite reachability table. At length 45, explicit witnesses are:
- odd positions \(3,8,11,12,13,14\) (all other steps even), yielding \((a,b)=(7422,7011)\pmod{8569}\);
- even positions \(24,40,44\) (all other steps odd), yielding \((a,b)=(5370,4674)\pmod{8569}\).

Positions are zero-based. Both have heading \(h=5\) and fix the locked 1, but the first preserves the sheet and the second swaps it. Their odd counts differ by 36, so their real affine slopes differ by a factor \(3^{36}\), despite their identical mod-19 affine maps. The square of each closed action agrees on the *whole carrier*; the archimedean distinction does not disappear.

For equality of the entire affine map at 11 as well as at 19, equality of slopes at 11 additionally forces the odd count difference divisible by five, because 3 has order 5 mod 11. Since the two maps both fix 1 there, this also suffices for equality of intercepts there. Thus \(|\Delta t|\ge15\). At \(v=36\) this would require the all-even and all-odd words at length 180. The all-odd has slope \(-1\) mod 41 there, but intercept \(-2\); it is not a return. At \(v=37\) the only qualifying counts are \(2,182\). With only two odd steps at offsets \(j<k\), the intercept numerator is \(3\cdot2^j+2^k\); its vanishing mod 41 would require \(2^{k-j}=-3\), impossible because \((-3)^{20}=-1\) mod 41. Thus length at least 190 is forced. At length 190 use:
- odd positions \(0,2,11,14\), giving \((a,b)=(862,5453)\);
- even positions \(110,175,185,187,188,189\), giving \((a,b)=(5042,5453)\).

Both maps have \(h=2\) and agree everywhere mod 209; their mod-41 multipliers are respectively \(+1,-1\), with zero intercept there. These sparse words attain the bound. The real slopes differ by \(3^{180}\).

Every literal word corresponds to a unique residue class mod \(2^L\) of legal inputs for the shortcut iteration. Inductively, after \(j\) steps the numerator is \(3^{o_j}n+B_j\) over \(2^j\); the next parity specifies one of the two lifts of the input class, because \(3^{o_j}\) is odd. CRT splices this with any chosen marked starting residue mod 8569. The two different words do not run from the same integer; they can start in the same marked residue on the same twelve-site carrier. The gaps in real slopes make this a concrete hostile test for using that finite carrier as a stand-in for an archimedean bound.

## 4. Apply the old aliquot signed extractor literally

In the twelve-site representation let \(R\) be the chosen cyclic heading shift acting on both sheets and \(T\) the complement, commuting with \(R\). For either pair above the difference of the permutation operators is
\[
 U_+-U_-=R^h(I-T)=2R^h\Pi_-, \qquad \Pi_-=(I-T)/2 .
\]
The earlier aliquot row \(P(z)=z-5z^2+7z^3-3z^4\) gives \(P(T)=-16\Pi_-\). Thus the two finite paths are literally separated by the old signed projector, after registering the shared heading. If the sheet is forgotten, the operator difference is zero; if only the sheet and heading are kept, the real slope is still lost. That is the exact signed comparison to carry back to the arithmetic reconstruction, not an equivalence between aliquot dynamics, Monster element orders, and Collatz.
