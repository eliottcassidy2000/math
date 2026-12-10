# Two synchronized nonsplit ghost axes have an exact lower root budget

In the [ghost special-fiber model](https://github.com/eliottcassidy2000/math/commit/ed872c637b78742321dcb0589cc25c5680458e74), take the missing indices to be \(k\ge2\) distinct primes \(q_1,\ldots,q_k\) other than the characteristic \(p\), and read \(G_r\) with \(r\) coprime to their product. Work over \(\mathbf F_Q\), requiring the **unordered multiset** of roots to be rational. Suppose
\[
\operatorname{ord}_{q_1}(Q)=\operatorname{ord}_{q_2}(Q)=f\ge2,
\qquad Q\equiv1\pmod{q_i}\quad(i\ge3).
\]
Then the smallest budget for a nonzero \(G_r\) is exactly
\[
f\,p\,2^{k-2}.
\]
When \(p\nmid f\), synchronizing the two nonsplit clocks removes the extra level needed with a [single nonsplit clock and split remaining axes](https://github.com/eliottcassidy2000/math/commit/1223b19097c6e9d2033cf0ccd21074e9dc94a898), under that result's hypotheses. For example \(\mathbf F_{11}\) with missing indices 7 and 19 and \(r=1\) needs precisely 33 roots: each nonsplit order is three. This is special-fiber arithmetic, not a statement about the full cochain construction.

## Lower bound: a clock orbit of nonzero slices

Discard zero roots and replace every root multiplicity by its least nonnegative residue modulo \(p\). This preserves all ghost equations, the observed ghost, and Frobenius-stability, while only decreasing the root count. In each nonzero coset of \(\mu_{\prod_i q_i}\), write the resulting multiplicities as an array on the product of prime axes. The missing \(q_i\)-power condition requires the line sum in direction \(i\) to vanish modulo \(p\): the other coordinates label the \(q_i\)-power fibers. This follows by Vandermonde separation of the nonzero fiber values from the missing power-sum equations.

A nonzero slice transverse to one axis has integer mass at least \(H=p2^{k-2}\). To see this, a nonzero one-dimensional residue array with sum zero has mass at least \(p\), and recursively in each additional dimension there must be at least two nonzero slices, since any nonzero cell needs another cell on its line.

Pick a nonzero coset array, and let its coset have Frobenius orbit length \(e\). The return Frobenius \(Q^e\) acts on its first axis by an affine transformation modulo \(q_1\), with multiplier \(Q^e\). If this multiplier is 1, then \(e\ge f\), and even one nonzero slice per coset gives the bound \(fH\). Otherwise the affine map has one fixed level and all other orbits have length \(f/\gcd(f,e)\), by translating to the fixed level. There are at least two nonzero slices along this axis by the line constraints, so some occupied level is not fixed. Its entire level orbit is occupied. Charging the \(e\) conjugate cosets gives at least \(e(f/\gcd(f,e))H\ge fH\).

## Upper bound: two disjoint synchronized matchings

On the first two axes pick nonidentity phases \(a\in\mu_{q_1}\), \(b\in\mu_{q_2}\). For \(0\le i<f\), put coefficient \(+1\) at \((a^{Q^i},b^{Q^i})\) and coefficient \(-1\) at \((a^{Q^i},b^{Q^{i+1}})\), taking indices cyclically. The two matchings are disjoint, the array is Frobenius-invariant, and all row and column sums are zero.

The observed character contribution is
\[
\sum_{i=0}^{f-1}a^{rQ^i}\bigl(b^{rQ^i}-b^{rQ^{i+1}}\bigr).
\]
It is a nonzero function on \(\mu_{q_1}\times\mu_{q_2}\): the \(2f\) displayed character pairs are distinct, since the first character determines \(i\bmod f\) and the two second characters there differ. Character independence holds as the group orders are prime to \(p\). It vanishes identically on \(a=1\) or \(b=1\), so we can choose nonidentity phases giving a nonzero contribution, as required above.

On each remaining split axis tensor with the difference of two distinct rational roots of unity. These differences have nonzero observed powers because \(r\) is coprime to every axis order. The final signed array is Frobenius-invariant, has every line sum zero, and has nonzero observed character. Convert \(+1,-1\) to positive multiplicities \(1,p-1\) (both are 1 if \(p=2\)). Each sign appears \(f2^{k-2}\) times, giving exactly the claimed budget.

## Divisible but unequal clocks also attain the larger clock bound

More generally, let the two nonsplit orders be \(f_1,f_2>1\). The lower bound above applied to the longer clock is \(\max(f_1,f_2)H\). If \(\gcd(f_1,f_2)>1\), the same two matchings can be indexed by \(0\le i<L=\operatorname{lcm}(f_1,f_2)\), giving an upper bound \(LH\). Each matching has \(L\) distinct cells. A cell in one matching cannot occur in the other: it would require an index difference congruent to zero modulo \(f_1\) and to one modulo \(f_2\), impossible when their gcd is greater than one. Row and column sums still cancel, since each matching has the same multiplicity at every level in each coordinate. The character-independence argument is unchanged: coprimality of \(r\) makes the exponent pairs exactly as distinct as the cells. This proves the upper bound with no cancellation or additional clock assumption.

Consequently whenever **one nonsplit order divides the other**, the exact budget is \(\max(f_1,f_2)H\), including unequal orders. For incomparable orders with common factor this gives bounds, not an exact minimum. If the orders are coprime, these particular two matchings coincide and give no witness.

## Coprime orders at arbitrary characteristic: exact budget inside a rational coset

For exactly two missing axes and coprime nonsplit orders \(f,g>1\), restrict to a **single rationally anchored coset**, meaning \(z\mu_{q_1q_2}\) with \(z\in\mathbf F_Q^\times\). In this sector the exact budget, for any characteristic, is
\[
\min_{1\le c<p}
\left(fgc+f[-gc]_p+g[-fc]_p+[fgc]_p\right)
=
p\min_{1\le c<p}
\left(g\left\lceil \frac{fc}{p}\right\rceil+
      \left\lceil \frac{f[-gc]_p}{p}\right\rceil\right),
\]
where \([x]_p\) is the least nonnegative residue modulo \(p\). This complements the large-characteristic coprime result, without assuming one coset is optimal among arbitrary conjugate coset configurations.

Indeed each nonfixed first-axis orbit has size \(f\), each nonfixed second-axis orbit has size \(g\), and their product is one simultaneous orbit because the orders are coprime. A Frobenius-invariant array is therefore constant on that block. A nonzero array satisfying both line-sum constraints must have a nonzero entry at the crossing of two nonfixed orbits: otherwise each nonfixed row has at most the unique fixed column available and is zero by its row sum, and the columns give the reverse statement. Keep a crossing block with value \(c\ne0\). Collapse every other level of the first axis to the fixed row and every other level of the second to the fixed column. The pushforward still has zero line sums and Frobenius invariance, and taking least nonnegative residues cannot increase the integer mass. Its crossing block is unchanged. Consequently its adjacent blocks are forced to have values \([-gc]_p\) on the fixed column and \([-fc]_p\) on the fixed row, and the corner is \([fgc]_p\). Their sum is the first expression above. The ceiling expression just groups the mass by columns.

Conversely the displayed four blocks give a valid invariant array for each \(c\). To ensure a nonzero observed ghost for this array, one may choose the two orbit generators in their respective root-of-unity groups. The character polynomial in those generators has a nonzero coefficient on every crossing monomial and those monomials cannot be supplied by the fixed row or column. Thus the polynomial is not the zero function. It vanishes if either generator is 1 by the line sums, so some nonidentity choices give a nonzero witness with exactly the desired mass.

If \(f<g\) and \(p>fg\), taking \(c=\lfloor p/g\rfloor\) gives the known value \(p(g+1)\). The formula also sees small characteristic: over \(\mathbf F_3\), the two missing primes 5 and 11 have orders 4 and 5; this sector costs 36 roots, not \(p(g+1)=18\). The formula does not exclude a cheaper configuration on several mutually conjugate cosets in this small-characteristic example.
