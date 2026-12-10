# Universal tame quotient for the finite-witness Witt enlargement

This develops [Fermat's dual arithmetic height test](https://github.com/eliottcassidy2000/math/commit/b1a3c58d0d633122229c705d5e92c339a822512c). The distinction between an algebraic extension and a profinite-continuous extension can be made exact in the whole ambient tame group. There is a canonical quotient on which all algebraic towers live, an explicit lattice test for finitely many marked loops, and a rigidity theorem for sequences of finite witnesses. None of this determines which marks or heights occur in the actual Habiro scalar image.

## The canonical quotient and its dual

Put \(T=\prod_i\mathbb Z/p^{d_i}\), with the indices countable; the arithmetic ambient is \(A=\mathbb Z_p\times T\). The filtration called p-adic here is the **algebraic** filtration \(p^nT\), not the product profinite topology of \(T\). Let \(D\) be the p-adic closure of the elements of bounded order. Explicitly
\[
D=\{x:\ \text{for each }n,\ \exists h\ \text{such that }d_i\ge h
             \ \Rightarrow\ x_i\in p^n\mathbb Z/p^{d_i}\}.
\]
A bounded-order vector has this property since its high-exponent coordinates have correspondingly high divisibility. Conversely, truncating such an \(x\) at depth \(h\) gives a vector of bounded order that agrees with it modulo \(p^nT\). Every additive map \(T\to\mathbb Z_p\) is p-adically continuous because it takes \(p^nT\) into \(p^n\mathbb Z_p\). It kills the torsion and therefore \(D\).

Write \(M=T/D\). It is p-torsion-free: \(px\in D\) forces \(x_i\in p^n\mathbb Z/p^{d_i}\) at sufficiently high depths, by applying the condition for \(n+1\). It is separated and complete for its p-adic filtration. Indeed \(T=\varprojlim T/p^nT\) by coordinating the compatible residues, and a compatible family modulo \(D+p^nT\) can be represented by a Cauchy sequence in \(T\) by correcting each successive representative by an element of \(D\). Separatedness is exactly closedness of \(D\).

Choose an \(\mathbb F_p\)-basis \(J\) of \(M/pM\) and arbitrary lifts. Writing one digit at a time in that basis gives
\[
M\ \simeq\ c_0(J,\mathbb Z_p)
=\{(a_j):\ \forall n,\ a_j\in p^n\mathbb Z_p\text{ for all but finitely many }j\}.
\]
Explicitly a digit is a finite linear combination, subtract it, divide by \(p\) uniquely using p-torsion-freeness, and repeat. Completeness makes the lifts converge, and reduction and division prove uniqueness. Thus all algebraic tame characters are exactly arbitrary elements of \(\prod_{j\in J}\mathbb Z_p\) in these coordinates; pairing with an element of \(c_0\) converges. No nonzero character from this tame sector is profinite-continuous: finitely supported vectors in \(T\) are dense for that topology and every such character kills them. The joint kernel of all those tame characters is exactly \(D\), since a nonzero element of \(c_0\) is read by a basis coordinate.

The size of the quotient is genuinely large when the depths are unbounded. Modulo \(p\), it is the product of the residue coordinates divided by vectors supported in bounded depths. Index a subsequence of strictly increasing depths by the finite binary words. For each infinite binary word take the indicator of its prefix positions. Different branches meet in only finitely many positions, so these indicators are independent modulo bounded depth. There are continuum many, the largest possible dimension given a countable original index set. The tame algebraic dual then has cardinality \(2^{2^{\aleph_0}}\), whereas the continuous arithmetic dual is the one cyclotomic copy of \(\mathbb Z_p\). This cardinality statement is ambient, not a count on the actual scalar comparison.

## Finite marks give an exact Smith lattice

For marked arithmetic images \(h_1,\ldots,h_r\), let \(v_j\in\mathbb Z_p^r\) record their \(j\)-th coefficients in \(\mathbb Z_p\oplus M\), also including the cyclotomic coordinate. Their simultaneous values under algebraic arithmetic characters form exactly the submodule
\[
L=\sum_j\mathbb Z_p v_j\subseteq\mathbb Z_p^r.
\]
Inclusion from left to right holds because the pairings converge and \(L\) is closed, being a submodule of a finite free module over \(\mathbb Z_p\). Inclusion in reverse uses finite linear combinations. In particular a finite collection of columns of this matrix generates the exact lattice, with elementary divisors supplied by Smith reduction. If these marks topologically generate a closed subgroup \(H\), every algebraic extension restricts continuously to \(H\), since \(p^nH\) is open in \(H\). Fermat's height criterion therefore makes \(L\) the finite-witness tower lattice on those generators. The rank is the rank of the projection of \(H\) into \(\mathbb Z_p\oplus M\), and the elementary divisors retain the extra integrality cost. This statement does not assume that the actual scalar image is finitely generated.

## Sequences of witnesses cannot create a ghost

Let \(\chi_n:A\to\mathbb Z/p^n\) be any sequence of continuous arithmetic witnesses for a fixed scalar tower at levels \(n\). If the reductions modulo every fixed \(p^k\) are Cauchy **in Haar probability on the ambient \(A\)**, then the witnesses glue to a continuous arithmetic tower. In fact two different homomorphisms into \(\mathbb Z/p^k\) disagree on at least \(1-1/p\) of \(A\): the kernel of their difference has index at least \(p\). Therefore Cauchy in probability forces the reductions to be eventually identical on all of \(A\) for each fixed \(k\). The eventual reductions are compatible, and give the continuous lift. Pointwise convergence on \(A\) or almost everywhere implies the same result. Conversely a genuine continuous tower has its compatible reductions as such a sequence.

So if a scalar tower is only separately arithmetic at each level, every witness sequence has some fixed precision at which pairs of arbitrarily late witnesses disagree on at least \(1-1/p\) of ambient loops. A compactness subnet or ultrafilter can hide this, but no sequence stable in ambient Haar probability can do so. Convergence or exact agreement only on the scalar image is still allowed and is precisely the phenomenon to distinguish.
