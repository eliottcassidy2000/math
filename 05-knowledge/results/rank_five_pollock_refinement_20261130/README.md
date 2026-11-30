# The rank-five determinant and an exact 3→5 tetrahedral move

**Proved:** a determinant-preserving refinement with two split pairs, the associated cubic family of square-root determinants, and a factored inverse for splitting two equal tetrahedra into four while preserving index sum. This is a result about marked representations, not a proof of Pollock's conjecture.

## 1. Why rank three and rank five can have the same determinant

Start with the [25-site block-constant lattice](../square_sum_345_leech_divisor_balance_20261130/README.md). Vary the masses to \(b=(r,s,t,s,1,1)\), with \(r>0\) even, \(t>0\) odd and \(s>0\). Write \(M=r+2s+t+2\). The lattice has coordinates \(x_i\in\mathbb Z\) with \(\sum b_i x_i=0\), and the squared length is \(\sum b_i x_i^2\). Eliminating the last singleton coordinate gives the old diagonal-plus-rank-one Gram matrix, and
\[
\det L_5=M r s^2t .
\]
Consider the involution that exchanges the two \(s\)-blocks and the two singletons. Its fixed coordinates have the form \((h,u,2j,u,v,v)\) with \(v=-rh/2-tj-su\); the odd mass \(t\) forces the displayed factor of two. The fixed rank-three Gram matrix is \(\operatorname{diag}(r,4t,2s)+2ww^{\mathsf T}\) with \(w=(r/2,t,s)\), and
\[
\det L_+=4Mrst .
\]
The anti-invariant lattice has coordinates \((0,a,0,-a,d,-d)\), Gram \(\operatorname{diag}(2s,2)\) and determinant \(4s\). The two integral eigenspaces sum to an index-four sublattice of \(L_5\). In fact the obstruction is precisely the pair of bits \((x_2+x_4,\ x_5+x_6)\bmod2\); both can be chosen arbitrarily by taking the \(t\)-coordinate of the right parity and solving for one singleton. Both bits vanish exactly when the pairwise half-sums and half-differences are integral. Therefore
\[
\frac{\det L_5}{\det L_+}=\frac{4s}{4^2}=\frac{s}{4}.
\]
**Both ranks have determinant 14,400 at \((r,s,t)=(12,4,3)\)**. Within this whole family the determinant survives the addition of two anti-invariant coordinates **if and only if \(s=4\)**. This is not a rank-preserving isometry. The new anti-invariant area is four and is exactly canceled by the index-four gluing of integral and half-integral coordinates.

This gives a lattice version of the [Neményi 3→5 system](../fixed_center_fractal_hyperelliptic_20261130/README.md) and the [divisor 3→5→7 chart](../perpendicular_refinement_20261116/DIVISOR.md): two refined pairs, a shared constraint, and an explicitly computed price for losing the transverse data. Here the 3→5 move adds two *signed modes*. It does **not** interchange unequal masses. The graph's 3↔4 swap is the change from counting vertices to counting edges. Permuting masses and transporting coordinates preserves the unmarked determinant; freezing a *marked* mass detects what moved. For the 25-site lattice the restriction \(x_i=0\) has determinant \((25-b_i)\prod_{j\ne i} b_j\), obtained by eliminating a remaining singleton. The 3-mark gives 4224; the 4-mark gives 3024. In particular the unmarked equal determinant cannot tell where the four-block sits. This is the same distinction as the earlier Golay tetrad test, which matches the four-site and four-edge blocks even though they have different lineages.

## 2. Detaching the cubic from the quadratic part

Let \(F(x)=(x^3-x)/6\). The lattice's form is literally the quadratic part of a weighted tetrahedral sum at a common center \(c\):
\[
 \sum_i b_i F(c+x_i)-M F(c)
 =\tfrac c2\sum_i b_i x_i^2+\tfrac16\sum_i b_i x_i^3 .
\]
At \(b=(12,4,3,4,1,1)\) this is a *25-term sum with repetitions*, not the unrestricted five-term Pollock problem. The rank-five geometry concerns six block means with one constraint, whereas five unweighted indices of fixed sum would have rank four. For arbitrary absolute centers, opening each equal pair symmetrically adds exactly \(su\,a^2+v\,d^2\) to the weighted tetrahedral total, where \(u,v\) are the two pair centers and \(a,d\) are the two antisymmetric displacements. These corrections use actual integer indices only in the positive window and on the correct lattice coset. This is the weighted version of the [two-pair cubic cancellation](../figurates_local_global_carry_and_norm_20261126/README.md); compare [Brady's seven-term theorem for a different cubic summand](https://arxiv.org/abs/1509.04316), where three paired directions plus a seventh term give more freedom.

There is a separate *unweighted* identity encoded by the determinant itself. Impose \(r=4t\) and \(s=4\). The determinant is \(64t^2\,5(t+2)\), a square precisely when \(t=5m^2-2\) for \(m\ge1\) odd. The first instance is \(m=1\), which is exactly the square-sum block system; the entire family has \(M=25m^2\). Its square-root determinant divided by 120 is
\[
\frac{\sqrt{\det L_5}}{120}
=\frac{m(5m^2-2)}3=F(2m)+2F(m).
\]
This is three tetrahedral terms, not a five-term existence theorem. The next step produces five *positive* tetrahedral terms in infinite subfamilies, without relying on zero padding.

## 3. Open two equal flanks, keeping the \(2m\) term fixed

We want four positive integer indices \(x_1,\ldots,x_4\) with
\[
 \sum x_i=2m,\qquad \sum F(x_i)=2F(m).
\]
This retains the full index sum and changes neither the tetrahedral total nor the cubic moment. A transfer out of each original flank independently is impossible: \(F(a)+F(b)<F(a+b)\) for positive \(a,b\), so both flanks cannot keep their old individual sums \(m\). Thus the splitting must move index mass between flanks, not just subdivide the old indices.

**An explicit rule.** Use \((x,x,m-x-d,m-x+d)\). On substituting and canceling, the moment condition is \(d^2=mx\). Exactly the solutions with this repeated-pair shape are
\[
 m=k v^2,\ \ x=k w^2,\ \ d=k vw,\qquad
 v/w>(1+\sqrt5)/2 ,
\]
with positive \(k,v,w\); one may take \(k\) squarefree and \(v,w>0\). This follows from the shared squarefree part of \(m\) and \(x\); the ratio test is precisely \(m-x-d>0\). Choosing \(w=1\) proves the move with **positive indices for every non-squarefree odd \(m\)**, since \(v\ge3\). For strictly positive tetrahedral values all indices must be at least two. If \(k>1\), it is odd and all new indices are at least three. If \(k=1\) and \(v\ge5\), choose \(w=2\); the smaller unequal index is \(v^2-2v-4\ge11\). Thus the only non-squarefree odd case not handled with strictly positive values is \(m=9\), where the inverse below excludes such a split. An example family with strictly positive terms is \(m=9k\), \(k\ge2\) odd:
\[
 F(18k)+2F(9k)=F(18k)+2F(k)+F(5k)+F(11k).
\]

**An exact inverse and a prime obstruction.** Any such split has a unique large index \(m+e>m\): if all four were at most \(m\), then their cubes would sum strictly below \(m^2\sum x_i\). The other three, \(a,b,c\), sum to \(m-e\). Let \(A=a+b,\ B=a+c,\ C=b+c\), ordered by sorting \(a,b,c\). The cubic identity is equivalent to
\[
 ABC=2me^2,\qquad A+B+C=2(m-e).
\]
For the proof, \(a^3+b^3+c^3=(a+b+c)^3-3ABC\); the two large cubes under this substitution sum to \(2m^3+6me^2\). Conversely \(A,B,C\) recover positive \(a,b,c\) exactly when they form a strict triangle with even perimeter. AM–GM gives \(27(e/m)^2\le4(1-e/m)^3\), hence \(e\le m/4\), with equality only at \((m/4,m/4,m/4,5m/4)\). A deterministic inverse enumerates \(1\le e\le\lfloor m/4\rfloor\) and positive divisors \(A\) of \(2me^2\) with \(A^3\le2me^2\). The other two cuts must be the integer roots of
\[
 X^2-\big(2(m-e)-A\big)X+2me^2/A.
\]
Check ordering, the square discriminant, and the triangle condition. This enumerates exactly the solutions up to permutation. Since **all three cuts are smaller than \(m\)**, a prime \(m\) cannot divide their product. For \(m=9\) the bound on \(e\) leaves only 1 or 2. If all three small indices are at least two, the cuts have product at least \(4^3>18\) for \(e=1\); for \(e=2\) the only small triple is \((2,2,3)\), whose cut product is 100 rather than 72. For squarefree composite \(m\), its prime factors must be covered by at least two cuts. This is a literal multiplication-table constraint, not a modular approximation. For example \(m=21\) works via \((1,6,9,26)\), with cuts \(7,10,15\); \(m=33\) works via \((3,9,13,41)\), with cuts \(12,16,22\). The first carries 7 and 3 in different cuts, like the marked-factor rather than unmarked-count view in the [square-sum wedge and divisor balance](../square_sum_345_leech_divisor_balance_20261130/README.md). The value 21 here is an **index**, not a Hamilton-path total.

Two controls keep the analogy honest:

* This move conserves the first and third powers of the indices, but **strictly decreases the second**: \((\sum x_i^2)^2 < (\sum x_i)(\sum x_i^3)=4m^4\) by Cauchy–Schwarz, since equality requires all four indices equal and that would violate the cube equation. It therefore transfers to every odd cubic without constant term, including the octahedral \(4F(x)+x\), but not to a cubic with a nonzero quadratic coefficient. This is the complementary direction to the [Walsh carry](../figurates_local_global_carry_and_norm_20261126/README.md), which keeps the first two moments and changes the third. The three cut variables are also where the older [Berggren/Walsh/5! archive](../../../07-reflections/berggren-three-branch-walsh-prime-five-factorial-synthesis-codex-20260814.md) puts the branching information; the new cuts constrain a *single input*, not the averaged moments of an entire tree.
* For the [cyclic tournament with a fixed singleton and two transitive flanks](../fixed_center_fractal_hyperelliptic_20261130/README.md), the Hamilton total is \(2^{a+b}-2^a-2^b+3\). At fixed \(a+b=2m\) it is uniquely maximized at \(a=b=m\). If one repartitions the four positive new column sizes into two pairs, neither pair can sum to \(m\), by the strict tetrahedral inequality above. Hence the tournament total **strictly decreases under every such pairing**. One should not use this cubic conservation move as an unqualified Hamilton-height conservation move.

## Replay

Run node verify.js. It checks the weighted Gram determinants, marked restrictions, the square-root determinant identity, and the repeated-pair construction. It checks the factor selector against an independent brute-force search at small orders and checks the two squarefree examples directly. The all-size statements are justified by the identities above.
