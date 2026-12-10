# A split-at-3 Artin cover with every cyclic exponent two and joint exponent three

December 10, 2026. The [two-axis Habiro comparison](https://github.com/eliottcassidy2000/math/commit/e76f8690150043cf70812fd12956c71a69a2c35a) separates the joint tensor-square obstruction from scalar Bocksteins in a finite quotient. The separation can be realized after inflation to **actual rational Galois representations**: for the cyclic cubic fields of conductors 73 and 307, all four nonzero cyclic directions have zero Bockstein, but a mixed cup product is nonzero. This also supplies a new marked test on the Habiro chart, without asserting that the test survives pullback.

Put \(k=\mathbf F_3\). For an algebra \(A=k^U\) of functions on a finite Galois set, call its exponent the least positive \(d\) for which \(j^{\otimes d}=0\), where \(j:\operatorname{fib}(k\to A)\to k\) is the fiber-to-unit arrow.

## Two globally liftable cubic characters, split together at 3

The numbers 73 and 307 are primes congruent to 1 mod 9. Let \(K_{73},K_{307}\) be their cyclic cubic cyclotomic subfields, with quotient characters \(\chi_{73},\chi_{307}\) written additively in \(k\). They are linearly independent by their different ramified primes, and each lifts to a \(C_9\)-valued character by the cyclic degree-nine subfield at the same conductor. Every linear combination lifts also, by adding chosen lifts in \(C_9\). Thus every scalar Bockstein on their two-dimensional span is zero over \(G_{\mathbf Q}\).

In a cyclic cubic cyclotomic subfield at \(q\), an unramified prime \(a\) splits iff \(a^{(q-1)/3}\equiv1\bmod q\). The four modular computations are
\[
 3^{24}\equiv1\pmod{73},\qquad 3^{102}\equiv1\pmod{307},\qquad
 307^{24}\equiv8\pmod{73},\qquad 73^{102}\equiv289\pmod{307}.
\]
Both fields and their \(C_3^2\) compositum are therefore split at 3. At 73, the first character is ramified and the second is nontrivial unramified; the roles reverse at 307. Both local fields contain \(\mu_3\). At either place, Kummer theory identifies \(H^1(-,k)\), after choosing \(k\simeq\mu_3\), with a two-dimensional vector space: one uniformizer class and one residue-unit class. The two restrictions are independent. The cup pairing into \(H^2(-,k)\) is perfect by the local Kummer norm pairing (equivalently local Tate duality; see [Serre, *Galois Cohomology*, Ch. II §5](https://link.springer.com/book/10.1007/978-3-642-59141-9)). It is alternating since the coefficient has odd characteristic, so the cup of this independent pair is nonzero. Hence \(\chi_{73}\smile\chi_{307}\ne0\) globally. Its restrictions at all other finite places vanish because both characters are unramified there and factor through the procyclic unramified quotient, which has 3-cohomological dimension one. This is a mixed obstruction at the two conductors, not at the split prime 3.

## Exact exponents on the rational source

For any of the four cyclic quotient directions of the compositum, the unit \(k\to k^{C_3}\) cannot retract equivariantly: invariant linear functionals are multiples of the sum, which kills the constant vector in characteristic three. Thus its exponent is greater than one. Its tensor square is zero over \(G_{\mathbf Q}\) by the [cyclic Bockstein identification](https://app.slack.com/archives/C0CR5PHT4LR/p1796902139727169) and liftability. To recall the algebraic point, in the finite cyclic source \(M=k^{C_3}/k\) is the length-two Jordan module, and \(M\otimes M\cong k\oplus k[C_3]\) (its unipotent difference has Jordan lengths three and one). The group \(\operatorname{Ext}^2(M\otimes M,k)\) is one-dimensional and comes from the trivial summand; the tensor square is therefore a scalar Bockstein on that summand. Inflation kills it here. Each cyclic exponent is exactly two.

For the full marking \(A=k^{C_3^2}\), tensoring either degree-one class with \(A\) kills it: \(A\) coinduces from the subgroup fixing the compositum, where the character restricts to zero (or use the acyclic regular module in the finite quotient and inflate). Hence the degree-two composite \(\chi_{73}\smile\chi_{307}\) factors through \(j^{\otimes2}[2]\): lift each of the two \(A\)-zero maps through the fiber of the unit after tensoring its target, and use naturality. Since the composite is nonzero, the tensor square of the full marking is nonzero. Its tensor cube is zero by [the threefold bound](absolute_shtuka_habiro_artin_threefold_nilpotence_20261210.md). Therefore the full exponent is exactly three, despite all cyclic exponents being two.

## Separate Habiro test

After exact monoidal pullback to the mod-3 Habiro chart, all four cyclic exponents remain at most two. If the mixed cup survives in degree two there, the full marking has exponent three, independently of the scalar Bockstein and degree-zero algebra-splitting tests. Both the cup and the exponents described above are computed on the **rational source**; the cup's actual Habiro image is not computed, and no assertion about the unrefined analytic overlap follows without it.
