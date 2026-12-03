# The ABC return clock, the prime 23 and the 759 octads

We use the physical Zeckendorf stripe \(CABCACABC\ldots\) with canonical substitution \(C\mapsto CA, A\mapsto B, B\mapsto CA\). The three letters already specify the types of changes at the growing Ferrers row. To read a rational orbit on this same stripe, choose the phase origin \(C=-7\) and the positive direction of the numerator map \(U(x)=(x^2-29)/4\); these choices give \(A=5,B=-1\). Dividing the numerators by four recovers the monic quadratic with constant \(-29/16\). The same three names can label the three distinct five-row diagrams at height 5988 by their proved cyclic readout. [Stripe conventions and exact letter addresses](../ferrers_zeckendorf_stripe_lanes_20261203/README.md) · [Diagram rotation and its three-state observable](../marked_simplex_rotation_20261203/ROTATION.md) · [Morton and Raianu, arithmetic properties of rational 3-cycles](https://arxiv.org/abs/2105.07435)

## A whole Zeckendorf row measures a prescribed derivative

**PROVED.** Between two successive occurrences of \(C\), the return word is \(CAB\) or \(CA\), omitting the terminal \(C\) in this notation. Write \(F=U^3\) for the third iterate and \(\lambda=F'(-7)=35/8\). Following forward arcs and taking the local inverse on each backward \(A\to C\) gives the germ \(F^{L_r}\) after the first \(r\) returns, with
\[
 L_r=\left\lfloor\frac{r+1}{\varphi}\right\rfloor,qquad
 n_r=2r+L_r,qquad (F^{L_r})'(-7)=\lambda^{L_r}.
\]
Here \(n_r\) is the number of physical cells consumed before the next \(C\). Following *only* forward arcs and inserting the shortest omitted segment instead gives exactly \(F^r\) and multiplier \(\lambda^r\).

Indeed the tile word on \(CA\) and \(B\) is the Fibonacci fixed word for \(P\mapsto PQ,Q\mapsto P\), with \(P=CA,Q=B\). Its substituted tiles are exactly the two return words, in Fibonacci order. Equivalently, the inherited exact one-based position of the \(j\)th \(C\) is \(\lfloor j\varphi^2\rfloor-1\). Subtract the first position and use \(\varphi^2=2+1/\varphi\) to obtain \(n_r\); precisely \(n_r-2r\) returns have three cells. The three forward derivatives multiply to \((-7/2)(5/2)(-1/2)=35/8\). On a short return, the local branch at 5 inverting \(U\) back to \(-7\) exists because the derivative at \(-7\) is nonzero. The adjacent forward and inverse steps cancel as germs. If only positive time is allowed, the sole shortest way from 5 back to \(-7\) passes through \(-1\). [Physical carries](../colored_ferrers_recursion_20261203/WORD.md) · [Prior multiplier and local lifting theorem](../multiplier35_8_mixed_radix_periods_20261203/README.md)

Every prescribed phase reappears within the next five physical addresses: successive \(C\)'s and \(A\)'s have gaps two or three; the \(j\)th \(B\) has address \(2\lfloor j\varphi\rfloor+j\), with gaps three or five. Thus whenever a particular one of the three diagram phases accepts an edit, the color schedule gives bounded waiting at that *same* height. A proof of an edit at the next height still needs its four summands.

## The two- and three-odd-step slopes select one exceptional prime

Let \(H_\epsilon(x)=(3x+\epsilon)/2\) with \(\epsilon=1\) or \(-1\), the odd shortcut on each signed choice. Since \(H_\epsilon(x)+\epsilon=(3/2)(x+\epsilon)\), its \(m\)-fold odd formula is valid on integer inputs exactly when \(x\equiv-\epsilon\pmod{2^m}\). The slopes of its second and third iterates are \(9/4\) and \(27/8\); their intercepts are \(5\epsilon/4\) and \(19\epsilon/8\). In particular the third slope is the derivative of the displacement \(F-\mathrm{id}\) at any cycle phase. A slope alone omits the intercept and the entry congruence.

**PROVED.** The sole odd prime where *one* odd shortcut and a *full* quadratic return have equal multipliers is 23. For every \(m\ge1\),
\[
 v_{23}\!\left(\lambda^m-(3/2)^m\right)=1+v_{23}(m).
\]
Indeed \(\lambda-3/2=23/8\) and \(\lambda/(3/2)=35/12=1+23/12\). The binomial expansion at 23 (or lifting the exponent) proves the formula. Thus a signed stripe return after \(r\ge1\) blocks agrees with \(L_r\) consecutive odd shortcuts to exactly \(1+v_{23}(L_r)\) digits of tangent precision. The proportion of \(r\) giving agreement modulo \(23^k\) tends to \(23^{1-k}\) for \(k\ge1\): the residues of \(\lfloor(r+1)/\varphi\rfloor\) modulo any \(q\) are equidistributed by the irrational rotation with angle \(1/(q\varphi)\). Any needed odd-run entry residue at 2 can be imposed simultaneously with a prescribed residue at 23 by CRT.

**CITED scope for matrix multiplication.** The November 24 preprint states that the square matrix multiplication exponent over every field is \(9/4\) in its formal arithmetic-circuit model. Its lower bound counts nonscalar multiplication/division gates; an independent exposition supplies the upper bound. The repository's weighted tournament block-squaring reduction makes that same exponent relevant to weighted adjacency products. In the shortcut calculation \(9/4\) compares output difference to input difference after two odd steps. The equality of rationals by itself supplies no algorithm or lower bound for circuits. [Primary theorem and circuit conventions](https://raw.githubusercontent.com/openai/math/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex) · [Shpilka's upper-bound exposition](https://eccc.weizmann.ac.il/report/2026/281/) · [Weighted block reduction](../two_sided_binary_metagraph_memory_20261202/README.md)

## From two 33-cycles to the two Golay factors

Modulo 23 the common slope is \(13=2^7\), of order 11. Its two orbits on nonzero residues are the quadratic residues and nonresidues. At the next precision the derivative alone suffices: on each of the three phases write \(x=r+23t\pmod{529}\). The return \(F\) sends \(t\mapsto13t\). The three phases combined therefore have two noncentral \(U\)-cycles of length 33. The reduction of a single \(U\) step need not preserve the quadratic character of \(t\); label these two cycles by their intersection with the chosen phase \(C\). The two orbits within this phase also index the two degree-eleven irreducible factors of \(\Phi_{23}\) over \(\mathbb F_2\), since squaring primitive roots multiplies the exponents by 2, another generator of the same subgroup. Either factor generates a binary quadratic-residue code of length 23; inversion interchanges the two conventions. Extending by the parity coordinate gives the binary Golay code with 759 words of weight eight. [Leech and Sloane, §1.6](https://doi.org/10.4153/CJM-1971-081-3)

The next precision distinguishes the two slopes. The exact identity \(3^{11}-2^{11}=23^2\cdot331\) gives order 11 for \(3/2\) modulo 529. Since \(35^{11}-8^{11}\equiv-23\pmod{529}\), the quadratic return multiplier has order 253 there. The earlier tube-lifting theorem with \(p=23,m=11\) now gives, modulo \(23^3\), precisely two \(U\)-cycles of length 759, two of length 33 and the original length-three cycle within the three marked tubes. Each 759-cycle consists of the points whose distance from their phase has valuation one, with one of the two slope cosets at \(C\). [Lifting theorem with its valuation hypotheses](../multiplier35_8_mixed_radix_periods_20261203/README.md)

## Both 759-point sets carry the same affine group

**PROVED.** Fix either 759-cycle and define, on it,
\[
 T(x)=x+23^2\pmod{23^3},\qquad J(x)=F^{23}(x).
\]
They have orders 23 and 11 and satisfy \(JTJ^{-1}=T^{13}\). In fact \(T\) leaves the phase and its first tangent residue unchanged; all 23 lifts of that residue occur in the given cycle by its length. The map \(F\) has order 253 on it. In each phase the first digit of \(J\) acts by \(13^{23}=13\bmod23\), and Taylor expansion gives \(J(x+23^2)=J(x)+13\cdot23^2\pmod{23^3}\). These permutations form the group \(G=C_{23}\rtimes C_{11}\). It acts regularly on each phase of this cycle: powers of \(J\) reach all eleven tangent residues in the phase and powers of \(T\) reach all lifts. Thus there are three free \(G\)-orbits of size 253.

On the extended Golay coordinates \(\mathbb F_{23}\cup\{\infty\}\), realize the same generators by \(t\mapsto t+1\) and \(t\mapsto13t\), fixing \(\infty\). Cyclic shifts preserve the punctured cyclic code; multiplication by 13 permutes its root exponents and preserves it as well. Both keep the parity coordinate. This action is free on the 759 octads. An element of order 23 has a single 23-cycle and one fixed coordinate; an element of order 11 has two 11-cycles and two fixed coordinates. Neither can stabilize an eight-subset. Every nonidentity affine element here is of one of these orders. Hence the octads also split into three regular \(G\)-orbits.

**Consequently there exists a \(G\)-equivariant bijection between either 759-step dynamical orbit and the 759 Golay octads.** Once the two group generators are identified there are exactly \(3!\,253^3=97{,}165{,}662\) such bijections, by independently matching the three orbits and selecting an image for one origin per orbit. This supplies a specific symmetry shared by the dynamical lifts and the Golay supports used in the Leech construction. The time order of the 759-cycle and the octad intersection relations are additional structure. In particular no permutation of the 24 coordinates can implement one full 759-cycle on octads: a coordinate permutation whose order is divisible by 23 uses a 23-cycle, leaving only one coordinate and forcing order exactly 23.

**PROVED with three explicit orbit representatives.** The three octad orbits have invariant descriptions once the finite coordinate is fixed as \(\mathbb F_{23}\). There are 253 octads containing \(\infty\). Among the 506 entirely finite octads, exactly 253 contain their own centroid \(8^{-1}\sum_{x\in O}x\) and 253 omit it. Both properties are affine-invariant. For a constructive proof take the cyclic generator \(g(z)=1+z+z^5+z^6+z^7+z^9+z^{11}\). Its reciprocal is the other degree-eleven factor since their product is \(\Phi_{23}\). Use these three extended supports:

| Phase | Polynomial before parity extension | Support | Finite centroid |
|---|---|---|---|
| \(C\) | \(g\) | \(0,1,5,6,7,9,11,\infty\) | — |
| \(A\) | \((1+z)g\) | \(0,2,5,8,9,10,11,12\) | 10, inside |
| \(B\) | \((1+z^2)g\) | \(0,1,2,3,5,6,8,13\) | 22, outside |

They lie in distinct orbits; the three orbits of size 253 exhaust the 759 octads. The assignment to \(C,A,B\) is a choice. Fixing the three colors leaves exactly \(253^3\) equivariant maps. One specific map follows by selecting \(y_C=-7+23\) in the first long orbit, \(y_C=-7-23\) in the other, and \(y_A=U(y_C),\ y_B=U^2(y_C)\). Indeed −1 is a quadratic nonresidue at 23. If \(x\) has phase \(i\), write it uniquely as \(T^aJ^j y_i\), with \(0\le a<23\), \(0\le j<11\). Return the finite relabeling \(t\mapsto a+13^jt\) of the listed octad (fixing infinity). This fully specifies a bijection for each dynamical orbit and can be inverted by the same 253-element orbit lookup. Applying \(j\) and \(a\) on either side now agrees by the generator relation. Following the physical color stripe visits the three octad types via its two return words. The checker verifies both explicit dictionaries against every point.

## The exact five-row chart admits just three synchronized offsets

**PROVED.** In the five-row norm-28 chart take
\[
 R(u,v)=((-u-3v)/2,(u-v)/2),\qquad \ell(u,v)=-1+6(u+2v)/7.
\]
If at all three positions of an orbit one requires \(\ell(Rz)=U(\ell(z))\), the only rational starting offsets are \((-1,-3),(5,1),(-4,2)\). The same statement holds modulo every \(p^k\) with \(p\nmid42\). In particular all three solutions remain isolated at every 23-adic precision, irrespective of the two centers \(c,3c\) and the singleton. This separates the 759 dynamical lifts from the exact four moving rows at 5988.

Indeed put \(x_i=\ell(R^iz)\), read subscripts cyclically, and let \(s_i\) be the elementary symmetric functions of the three readings. The identity \(I+R+R^2=0\) gives \(s_1=-3\). Summing \(U(x_i)=x_{i+1}\) gives \(\sum x_i^2=75\), hence \(s_2=-33\). Since \(\sum x_i x_{i+1}=s_2\), multiplying the dynamical equation by \(x_i\) and summing gives \(\sum x_i^3=-219\). Newton's identity now gives \(s_3=35\). Thus the cubic of observations is
\[
 X^3+3X^2-33X-35=(X+7)(X-5)(X+1).
\]
Its roots are distinct mod every prime outside 2 and 3. If its product vanishes modulo \(p^k\), only one factor can be divisible by \(p\); that factor must vanish modulo \(p^k\). Hence \(x_0\) is one of the three prescribed phases and \(x_1=U(x_0)\) fixes the next. The affine map \(z\mapsto(\ell(z),\ell(Rz))\) has determinant \(-18/7\), a unit at each stated prime. This determines the offset, and substitution supplies the three solutions. For any composite modulus \(M>1\) coprime to 42 there are exactly \(3^{\omega(M)}\) solutions by CRT: each prime divisor chooses its own cyclic origin. Different choices across primes need not agree with one global origin. All have norm 28 modulo \(M\).

Run `python3 -B phase_check.py` in this directory to regenerate the stripe returns, the lifting orders, the finite tube cycles, the generator conjugation on both long cycles and the octad classification. [Exact checker](phase_check.py)
