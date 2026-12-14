# Exact chart obstructions on the two-mark Frobenius necklace

The [two-ordered-mark necklace dictionary](https://github.com/eliottcassidy2000/math/blob/34285aa11fcaf465037119932c5522d3688814b5/research/ramanujan_projective_marked_four_sets_all_field_degrees.md) and the [fixed-class versus fixed-chart distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/c96a492ab5a8e91f64ac65f99ed21fb607cd6232/cards/marked-ray-escape/quadratic-descent-obstruction.md) combine into a congruence for every bank size and any characteristic.

Over \(K=\mathbf F_{s^n}\) normalize the ordered marks to \(0,\infty\); write \(M=s^n-1\), and identify remaining points with addresses in the cyclic group \(C_M\) via any primitive generator \(g\). The geometric necklace is a subset up to translation. Suppose its stabilizer under translations has size \(h\), so the bank is the full preimage of an aperiodic set \(Y\subset C_m\), \(m=M/h\). If the class is Frobenius-stable, there is a unique \(b\in C_m\) for which \(sY+b=Y\). Write \(S=1+s+\dots+s^{n-1}\); aperiodicity gives \(Sb=0\pmod m\).

**Chart existence and exact count.** In the containing field \(\mathbf F_{s^{nu}}\), put \(D_u=(s-1)/\gcd(s-1,u)\). The class has a Frobenius-fixed normalized representative with the ordered marks at \(0,\infty\) if and only if
\[
\gcd(m,D_u)\mid b.
\]
When it has such charts, the number of distinct normalized representatives in that field is exactly
\[
\gcd(s-1,u)\,\gcd(m,D_u).
\]
A normalized chart fixes both marks individually and preserves the unnamed subset setwise. Counting representatives with other positions for the ordered marks is a different question.

To prove the formulas, scale the original normalized configuration by \(c\) in the larger field. Its unnamed set is stable iff \(c^{s-1}=g^{b'}\) for some \(b'\equiv b\pmod m\): those lifts are exactly the multipliers taking the \(s\)-power of the old bank back to that bank. The equation in the larger cyclic multiplicative group is solvable exactly if \((s-1)\mid u b'\). Indeed the exponent of the embedded \(g\) is a unit on its subgroup times \((s^{nu}-1)/M\), and this last number is \(u\pmod{s-1}\). This is a simultaneous congruence \(b'\equiv0\bmod D_u,\ b'\equiv b\bmod m\), so there are \(M/\operatorname{lcm}(m,D_u)\) lifts if compatible. Each has \(s-1\) solutions \(c\); divide by \(h\), the size of the scaling stabilizer, to count distinct normalized charts. This also proves that the least repair multiplier is
\[
\prod_{\ell:\,v_\ell(b)< v_\ell(\gcd(m,s-1))}
  \ell^{\,v_\ell(s-1)-v_\ell(b)}.
\]
The comparison of valuations is independent of the representative of \(b\) mod \(m\). Every containing extension repairs the bank exactly when its multiplier is divisible by this product.

## Which obstructions can appear?

Changing the necklace representative shifts \(b\) by \((1-s)c\). Thus the possible residues of stable returns lie in the finite cyclic group
\[
\ker(S:C_m\to C_m)/(s-1)C_m,\qquad
\text{of order }\frac{\gcd(m,S)\gcd(m,s-1)}{m}.
\]
The trivial residue is exactly the base-field descent test above; the quotient need not be fully realized at a specified subset size. Its order divides \(n\), since multiplication by \(s\) is trivial modulo \((s-1)C_m\) and \(S\) acts there as \(n\). It also divides \(s-1\). Hence for **every** bank with two ordered marks, if \(\gcd(n,s-1)=1\) there is no descent obstruction. In particular the even-field unmarked quadratic obstructions cannot be stable with any two chosen ordered marks. In odd characteristic there can be marked obstructions: over \(\mathbf F_9\) take \(m=4\), \(h=2\), \(Y=\{0,1\}\) in \(C_4\), and \(b=1\) (multiplication by 3 followed by adding 1). This gives the marked six-point bank \(\{0,\infty,1,g,g^4,g^5\}\). Its base test fails, and every even repair multiplier gives exactly two normalized charts. Exhausting all 256 cyclic masks on \(C_8\) gives exactly one non-descending two-mark projective class. This is separate from the [unmarked F₉ harmonic pentagon](https://github.com/eliottcassidy2000/math/blob/b66853f5a2346ec1899d6c02fd31322ba5108252/research/pgl2_f9_fixed_classes_without_fixed_charts_harmonic_pentagon_20261214.md).

## Exact census by obstruction, without listing sets

For \(e\mid\gcd(m,|Y|)\), compute the fixed-subset polynomial of \(x\mapsto sx+b\) on \(C_{m/e}\) using the [gcd fixed-power rule](https://github.com/eliottcassidy2000/math/blob/34285aa11fcaf465037119932c5522d3688814b5/research/ramanujan_projective_marked_four_sets_all_field_degrees.md). Take the coefficient of \(z^{|Y|/e}\) and weight it by \(\mu(e)\); sum over \(e\). This counts exactly the aperiodic sets on \(C_m\) preserved by that return: having a translation stabilizer containing the subgroup of order \(e\) is precisely the preimage condition. To count necklaces with any obstruction residue, sum this output over \(b\) in that residue modulo \((s-1)C_m\) and divide by \(m\). Each aperiodic necklace has exactly \(m\) representatives, and exactly one stabilizing \(b\) per representative. For a fixed total number of unmarked members, then sum over \(h\) dividing that number and \(M\). This is a finite cyclic-descent result, not an assertion about unmarked classes or absolute shtuka.
