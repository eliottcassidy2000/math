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
