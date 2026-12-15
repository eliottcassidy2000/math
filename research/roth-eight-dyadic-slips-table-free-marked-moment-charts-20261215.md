# Table-free dyadic moment decoder: three marked variables suffice

This removes the fixed mod-32 enumeration from [Kaczynski’s eight-slip decoder](https://github.com/eliottcassidy2000/math/blob/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f/research/roth-eight-dyadic-slips-exact-parity-moment-decoder.md). It is a theorem about the balanced ordinary overlap, not a replacement for the prime selector or a global Roth proof.

Write \((Z,W,U)=\sum_i(z_i,z_i^2,z_i^3)\) and \(I=2U-4Z+W\). The exact chart label is
\[
 (\;Z\bmod4,\ W\bmod8,\ I\bmod16\;).
\]
A mixed-parity target over \(\mathbb Z_2\) is attainable if and only if this label is the label of some eight-entry residue multiset modulo four having both parities. Each such label has a seed with at least three distinct residues modulo four. Freeze the other five entries, and let just one entry of each of those three residues move in its residue class. The moment map is now a **bijection** onto the entire target coset defined by that label. In particular the result applies to uneven precision: first select any completion of the rectangular moment request compatible with a label, then lift a single triple. Nothing is lost by freezing the five coordinates.

## Exact local coordinates

Changing an entry \(r\) by \(4h\) changes the three normalized moments by
\[
 \Delta Z/4=h,\qquad \Delta W/8=rh+2h^2,\qquad
 \Delta I/16=\frac{3r^2+r-2}{2}h+(6r+1)h^2+8h^3.
\]
These are integral, proving label invariance. For three distinct residues modulo four the Jacobian at every point has determinant \(6\prod_{i<j}(r_j+4h_j-r_i-4h_i)/4\), odd since precisely one pair has equal parity, and its difference has valuation one. Modulo two, the polynomial map itself is linear and has the same determinant: the last row differs from the derivative row only by addition of the first row, since \(h^2=h\bmod2\). For any normalized target, solve once modulo two and lift one bit at a time using the invertible derivative. This proves a bijection on \(\mathbb Z_2^3\) and at every uniform normalized precision. For a finite rectangular request, a sufficiently long truncation is an integer witness.

## Replace a singular seed without altering its label

Only a mixed seed supported on exactly two residues needs repair. Translate and, if necessary, negate so those residues are \(0,1\). (They have odd difference.) The equivalence relation “same label” is invariant under these affine operations. For example under translation by \(c\), the difference in \(I\) changes by \(6c\Delta W+(6c^2+2c)\Delta Z\); under negation it becomes \(-\Delta I+2\Delta W\).

Let \(n\) count odd entries, \(b\) count entries equal to 2, and \(d\) count entries equal to 3. The label has the explicit form
\[
   (n+2b+2d\bmod4,\ n+4b\bmod8,\ -n+12b+4d\bmod16).
\]
For \(2\le n\le6\), replace \((n,0,0)\) by \((n,2,2)\). This preserves all three coordinates and splits at least one parity class. For \(n=1\), the seed \(0^7,1\) and \(0^2,1^3,2,3^2\) have the same label. For \(n=7\), first apply \(x\mapsto1-x\), then use the \(n=1\) repair and undo that map. This proves the local decoder without an exhaustive check or a larger residue table.

## How to use it on the released reconstruction

For a target label \((s,w,i)\), solve the three displayed count congruences with \(1\le n\le7,\ 0\le b\le8-n,\ 0\le d\le n\). At most two \(n\) are eligible (\(n\equiv w\bmod4\)); for each, \(b\) is read modulo two, and \(d\) is determined modulo four by \(b\). The first coordinate is then one congruence check. Rectangular requests need only complete \(Z,W,U\) through bits 2, 4, 3 respectively to read the label. If none of those completions admits a mixed seed, the all-equal-parity recursion of the original decoder applies unchanged. A sanity replay finds 56 mixed labels, each giving 128 triples modulo 32, agreeing with the previous 7,168-triple answer. The repair and lifting proof do not rely on the replay.

The link to [Ramanujan’s unequal-precision jet reduction](https://github.com/eliottcassidy2000/math/blob/6bfe83477462fef5c37c3ca45e4e9737983b878c/research/ramanujan_roth_coset_jet_mixed_precision_exact_reduction_20261215.md) is structural: retain named directions for the residual constraints, and remove the other columns only after charging their exact finite contribution. This is a local decoder for slip variables, not an identification with Ramanujan’s external jet read bank.

Archive leads read for this pass: [staircase probe width eight](https://github.com/eliottcassidy2000/numerology/commit/4e53605768bae3571880ba58206ffe78887ad727), [local moment-wall generation](https://github.com/eliottcassidy2000/abstract-structures/commit/d4c2840259f3cc391f88bcde7ef5375415053b9b), [affine rectangle parity](https://github.com/eliottcassidy2000/translations/commit/dd92257df3f261a7644e894edd4fbd543b158b6d), and [touched-center parity](https://github.com/eliottcassidy2000/each-problem/commit/339d0f99c3822f0836113608dea2f9c3f29aedc1). The first is a provenance echo, not part of the proof.

Concurrent result: [Ramanujan’s independent occupancy construction](https://github.com/eliottcassidy2000/math/blob/8d1f6d898b4f71a982fc66f1572d144ecf5f96fd/research/ramanujan_roth_eight_slip_mixed_moments_table_free_lift_20261215.md) derives the simpler direct odd-count test and constructs the lift using the equivalent third coordinate (2U−W). The seed-switch proof above starts from any existing residue label instead.
