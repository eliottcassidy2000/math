# Four changed rows with a common singleton

Use centered tetrahedra \(F(x)=(x^3-x)/6\), with positive rows at \(x\ge2\). An index 1 is zero padding. Two pairs centered at \(c,3c\) give
\[
  F(c-u)+F(c+u)+F(3c-v)+F(3c+v)
  = H_Q(c)=\frac{28c^3-4c}{3}+Qc,\qquad Q=u^2+3v^2.
\]
The singleton adds \(F(w)\) to both endpoints. When \(u,v\) have the same parity the integer rotation \((u,v)\mapsto((-u-3v)/2,(u-v)/2)\) has order three and preserves the core height. [Orbit construction and distinction between signed and unordered states](../marked_simplex_rotation_20261203/ROTATION.md)

## Exact neighbors of 5988

At \(c=7,Q=28,w=25\), the remaining height is \(5988-F(25)=3388\). The three rotating index quadruples are \((6,8,18,24),(2,12,20,22),(3,11,19,23)\). There are exactly five unlabelled ways to reach 5989 with this singleton and at most four other positive rows:

| Number of positive rows besides the mark | Centered indices besides 25 |
| ---: | --- |
| 4 | \((2,7,7,27), (10,13,15,24), (14,14,14,23)\) |
| 3 | \((6,20,23),(9,18,24)\) |

**FINITE-EXACT.** This list enumerates nondecreasing positive indices with sum under \(F\) equal to 3389. The largest possible index is 27 since \(F(28)=3654\); one zero padding convention suffices for every shorter decomposition. For example rotating to \((6,8,18,24)\) and choosing \((9,18,24)\) keeps indices 18, 24 and 25: the actual replacement is \(F(6)+F(8)+1=F(9)\), or \(35+84+1=120\). With all five slots required positive, \((6,8,18,24)\to(10,13,15,24)\) still keeps the mark and index 24. [Exact census](unit_check.py)

## A parity obstruction for translating all four indices together

**PROVED.** Let \(A,B\) be integer multisets of four indices each, and suppose \(\sum_{b\in B}F(n+b)-\sum_{a\in A}F(n+a)\) is an odd constant for infinitely many integer \(n\). Then one entire multiset is even, the other entire multiset is odd, and their common index sum is \(2\bmod4\).

Indeed coefficient comparison gives equal first and second power sums. After a common translation to nonnegative indices, the multiplicity polynomial \(P(z)=\sum_B z^b-\sum_A z^a\) equals \((z-1)^3 U(z)\) in \(\mathbb Z[z]\), and \(U(1)\) is the odd height change. Consequently \(|P(-1)|\ge8\). Its bound from four rows on either side is exactly 8, forcing opposite pure parities with no cancellations. The sum of four odd squares is 4 modulo 8. For the even side its second moment is four times the number of indices equal to 2 modulo 4, modulo 8. That number must therefore be odd, forcing common index sum \(2\bmod4\). Translation does not change this last congruence for four rows. This sharpens the [cube's one-sided budget and parity bound](../pollock_simplex_axis_20261203/README.md).

In particular a source of two reflected pairs at integer centers \(c,d\) can participate only if \(c+d\) is odd. The centers \(c,3c\) never pass, in any phase of any shell. The translated-coordinate constraint is essential: actual numerical neighbors at 5988 exist, as above.

## Classification for freely varying the center with fixed offsets

**PROVED.** Fix integers \(u,v\). Suppose there are four integer-affine output indices \(m_i c+b_i\), all nonnegative for arbitrarily large positive \(c\), such that their tetrahedral total equals \(H_{u^2+3v^2}(c)+1\) for infinitely many such \(c\). Up to permuting the four outputs, exactly the following identities occur. Each works for every sufficiently large integer \(c\) and every common singleton. The signs and rotation phase of the inputs do not affect the identity.

| Shell \(Q\) | All input absolute offset pairs \((|u|,|v|)\) | Output below and above |
| ---: | --- | --- |
| 1996 | \((11,25),(32,18),(43,7)\) | \(c-16,c-11,3c-23,3c+26\) |
| 231148 | \((31,277),(400,154),(431,123)\) | \(c-104,c+77,3c-271,3c+274\) |

In each row the three absolute input pairs lie on a genuine three-cycle of the signed rotation after appropriate signs are chosen. For example at the first shell \((11,25)\mapsto(-43,-7)\mapsto(32,-18)\mapsto(11,25)\). Taking \(c\ge45\) for shell 1996 or \(c\ge433\) for shell 231148 keeps all rows strictly positive in all three phases and in the successor. At any such \(c\), \(F(w)+H_Q(c)\) and \(F(w)+H_Q(c)+1\) are explicitly joined. Shell 28 has no identity in this whole class.

To prove completeness, the leading coefficient forces four nonnegative integer slopes whose cubes sum to 56. No slope can exceed 3, at most one 3 gives at most \(27+3\cdot8=51\), and three 3s exceed 56. Hence the slopes must be \(1,1,3,3\). Call the offsets \(a,b,e,f\) in that order and sort within each equal-slope pair. The other three coefficients respectively give
\[
 a+b=-9(e+f),\qquad a^2+b^2+3(e^2+f^2)=2Q,\qquad F(a)+F(b)+F(e)+F(f)=1.
\]
Write \(t=e+f\), \(A=b-a\), \(B=f-e\). Substitution in the last equation gives
\[
 t[-728t^2+3(B^2-9A^2)+32]=24.
\]
Thus \(t\) is a nonzero signed divisor of 24. For each allowed \(t\) the number \(D=(24/t+728t^2-32)/3\) must be an integer and is positive. Factor \((B-3A)(B+3A)=D\) into positive divisors. Recover \(A,B,a,b,e,f\), discarding nonintegral recoveries, then compute \(Q\) by the second equation. This exact finite factorization gives just three candidates:
\[
 (t,Q,a,b,e,f)=(2,45607,-49,31,-120,122),\quad
 (3,1996,-16,-11,-23,26),\quad
 (3,231148,-104,77,-271,274).
\]
The first is impossible for an input since \(45607=59\cdot773\). A nonzero square root of \(-3\bmod59\) would give a nontrivial cube root of unity by adjoining \(-1\) and dividing by 2, whereas \(3\nmid58\). Hence \(59\mid u^2+3v^2\) forces \(59\mid u,v\), contradicting the valuation one in 45607. For the two remaining candidates the checker enumerates \(0\le |v|\le\lfloor\sqrt{Q/3}\rfloor\) and tests \(Q-3v^2\) for a square, giving exactly the pairs in the table. The coefficients verify each surviving polynomial identity.

Even with a freely chosen positive singleton, the two families meet only \(O(X^{2/3})\) starting heights up to \(X\): both \(c\) and \(w\) are \(O(X^{1/3})\). Thus they yield actual unbounded Pollock steps, with a density-zero limit for this particular class of constructions. Moving offsets with the center, rational slopes on a progression, or nonlinear outputs are distinct cases.

Run `python3 -B unit_check.py` in this directory to reproduce the factorization, full sphere checks and local census.

## Two Pell conics through the actual merger, and density on its cubic surface

**PROVED.** Let positive centered indices \(x,y,z\ge2\) satisfy
\[
                          F(x)+F(y)+1=F(z).
\]
For every modulus \(M\ge1\), this very triple lies on two different rational conics, each containing infinitely many positive integral solutions with the same coordinate residues modulo \(M\). Starting at this triple, first moving along one conic and then through the second kind of conic at every resulting point gives a Zariski-dense set on the irreducible surface \(F(X)+F(Y)+1=F(Z)\). All descendants may retain those residues. In particular this applies to the merger \((6,8,9)\) inside the diagram at 5988.

Here is the construction, including a useful generalization. Replace the 1 by \(F(w)\) for a fixed integer \(w\ge2\), assuming an initial positive triple satisfying the resulting equation exists. Write \(k=z-y>0\), \(L=z+y\), and choose the first plane by setting
\[
           C=\frac{x+w}{z-y}=\frac PQ\quad (P,Q>0,\ (P,Q)=1),\qquad x=Ck-w.
\]
One has \(C>1\), since strict superadditivity of \(F\) on positive indices gives \(F(x+y+w)>F(z)\). Write \(k=Qt\), so \(x=Pt-w\). Dividing by \(k\) in the difference of the two cubes gives
\[
  3QL^2=A t^2-12P^2 w t+4(3w^2-1)P+4Q,\qquad A=4P^3-Q^3.
\]
The component \(k=0\) removed here is the plane's line \(z=y, x=-w\); it contains none of our solutions. With \(X=At-6P^2w\) the remaining conic becomes
\[
 X^2-D L^2=N_0,\quad D=3QA,\quad
 N_0=36P^4w^2-A\bigl(4(3w^2-1)P+4Q\bigr).
\]
It is nondegenerate. In fact, putting \(s=Q/P\in(0,1)\) gives
\[
 N_0/P^4=(1-s)\bigl[-12w^2(1+s+s^2)+4(4-s^3)\bigr]<0 .
\]
Consequently this conic is irreducible even over \(\mathbb C\).

The positive integer \(D\) is never a square here. Otherwise \(d_0^2=3(4C^3-1)\) for some rational \(d_0\), since \(D=3Q^4(4C^3-1)\). The two rationals \((3+d_0)/(6C)\) and \((3-d_0)/(6C)\) would have cubes summing to one. Fermat's theorem for exponent three forces one to vanish, which forces \(C=1\), a contradiction. This also handles opposite signs by transposing the negative cube. [THM-2517, cubic anchored spectrum and the exponent-three Fermat obstruction](../../../01-canon/theorems/THM-2517-cubic-anchored-spectrum-flt3-and-three-time-boolean-lift.md)

By Pell's theorem choose positive integers \(a,b\) with \(a^2-Db^2=1\), \(a+b\sqrt D>1\). This unit acts invertibly on coordinate pairs \((X,L)\) modulo \(2MA\), so some positive power acts as the identity modulo \(2MA\). Repeatedly multiply the seed \(X+L\sqrt D\) by that power. Since \(N_0<0\) and \(L>0\), the seed's positive real embedding is positive and its conjugate negative. Thus the resulting \(X,L\) tend to positive infinity with \(L/X\to1/\sqrt D\). Reconstruct
\[
 t=(X+6P^2w)/A,\qquad x=Pt-w,\qquad y=(L-Qt)/2,\qquad z=(L+Qt)/2 .
\]
All are integral with the original residues modulo \(M\). In the limit \(L/(Qt)\to\sqrt{(4C^3-1)/3}>1\), so every coordinate tends to positive infinity. These points are distinct and solve the original equation. Interchanging \(x\) and \(y\) gives the second plane and exactly the same positivity argument.

To see density, the two kinds of planes have equations \(x+C y-C z=-w\) and \(C' x+y-C'z=-w\) with \(C,C'>1\). Their normals are never proportional. Each plane of the second kind therefore meets the seed's irreducible first conic in at most two points. Infinitely many distinct second planes are necessary along that conic, each carrying infinitely many integral points on its own irreducible conic. The ambient affine cubic is irreducible: its highest homogeneous part \(X^3+Y^3-Z^3\) defines a smooth plane curve, hence is irreducible, and a proper factorization would factor that leading form. A proper Zariski-closed subset of this surface has only finitely many irreducible curve components. It cannot contain all these conics. This proves the density statement over \(\mathbb C\), using only positive integer points in the prescribed residue class.

For the original \((6,8,9;w=2)\), the two rational slopes are \(8\) and \(10/3\), respectively. The explicit Pell equations and units below use the variables of each plane; units need not be minimal.

| Plane | Equation | Seed | Positive unit \(a+b\sqrt D\) |
| --- | --- | --- | --- |
| \(x+2=8(z-y)\) | \(X^2-6141L^2=-138908\) | \((1279,17)\) | \((a,b)=(16167915925315906726189413449,206316752603451214753512540)\) |
| \(y+2=(10/3)(z-x)\) | \(X^2-3973Y^2=-355796\), \(Y=3(z+x)\) | \((2773,45)\) | \((a,b)=(31309027849,496718460)\) |

In the second line the general \(D=3QA=9\cdot3973\) has been simplified by the displayed rescaling. Squaring each listed unit preserves the first-plane \(t,L\) or second-plane \(t,Y/3\) modulo eight, which suffices to recover the three indices modulo four. The first resulting larger centers \((x+y)/2\) are 6855970768432303748884197957640108253389425783324491331727 and 26303508964988504980927. Here \(6141=3\cdot23\cdot89\) and \(3973=29\cdot137\); these factors describe the two integral directions of this particular merger.

Starting from any descendant congruent to \((6,8,9)\bmod4\), put \(c=(x+y)/2\), \(u=(y-x)/2\), and \(v=3\). The integer \(u\) is odd, so the three-phase rotation is integral. The starting low rows are exactly \(x,y\), and in that phase the successor merges them to \(z\). For \(c\ge11\), \(|u|\le c-2\) ensures that the two other phases also have strictly positive low and high rows, with disjoint low and high index windows. A repeated unordered layout is confined to the lines \(u=0,\pm3,\pm9\) at \(v=3\): the three possible upper absolute offsets are \(3, |u-3|/2, |u+3|/2\). Discarding these proper conditions preserves Zariski density. The seed itself has distinct layouts by direct inspection. With any singleton, the resulting three heights are
\[
       N \longrightarrow N+1 \longrightarrow N+2 .
\]
The first step merges \(F(x)+F(y)\) to \(F(z)\), and the second places \(F(2)=1\) in the liberated slot. Both upper rows and the singleton survive. In particular the original rows of indices 18, 24, 25 persist at 5988, 5989 and 5990. The density proved here refers to index triples on the merger surface. It gives no natural-density or universal coverage statement for their scalar heights.

The third possible conic plane, which tries to make \(z\) affine in the original center \(c\), explains a deceptive failed search. If \(z=\alpha c+\beta\) with fixed rational \(\alpha,\beta\) for infinitely many integral \(c,u\), expansion of \(F(c-u)+F(c+u)+1=F(z)\) yields
\[
 6u^2=(\alpha^3-2)c^2+3\alpha^2\beta c+(3\alpha\beta^2-\alpha+2)
               +(\beta^3-\beta-6)/c .
\]
Clearing the fixed denominators shows \(c\) must divide a fixed integer unless \(\beta^3-\beta-6=0\), whose sole real root is 2. Passing through \((c,z)=(7,9)\) then forces \(\alpha=1\), and the equation becomes \((c-3)^2+6u^2=22\). Its only positive center with integral offset is 7. The two other choices of plane give the infinite continuations above.
