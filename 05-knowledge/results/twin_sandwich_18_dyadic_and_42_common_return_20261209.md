# The 18 sandwich, the dyadic tower, and one integral return for the 42 comparison

**PROVED:** a joint classification of the 18 and 20 clock completions in the balanced divisor family; the exact signed synchronization of the two twin-prime sandwiches; and a bounded-norm, return-intertwining comparison that retains the integral defect on \(2,4,8\). This is a finite comparison model, not a prime-tuples theorem or an absolute shtuka.

Read with the [dyadic gate and signed wheel](simplex_tournament_mod18_20261205/TWIN-WHEEL-CONDUCTOR-TILING-PRODUCT.md), [inward signed rail](simplex_tournament_mod18_20261205/GHOST-COLLATZ-TWIN-RAILS.md), [2,4,6,8 tetrahedral split](twin_sandwich_2468_tetrahedral_gate_20261209.md), and [prime hexagon versus integral square](prime_hexagon_integral_square_20261208/README.md). The [20–41–42 divisibility and rank notebook](aliquot_20_41_42_equivariant_comparison_and_rank_budget_20261209.md) provides the close case and the finite-order rank bound. The [mod-19 hexad phases](aliquot_mathieu_mod19_phase_and_integral_lift_20261209.md) distinguish ordinary permutation parity from the half-turn. The primitive-prime convention is that of [Zsigmondy](https://zenodo.org/records/2131326); the calculations below need no new primitive-divisor theorem.

## 1. Keep the three roles of the numbers separate

As actual sandwich centers the old \(2,4,8\) read \((1,3),(3,5),(7,9)\): unit, genuine twin pair, prime square. On the inward legal odd rail the last pair runs through
\[
       8\to12\to18\to27,\qquad
       (7,9)\to(11,13)\to(17,19)\to(26,28).
\]
Here the lower and upper odd endpoints use \(x\mapsto(3x+1)/2\) and \(x\mapsto(3x-1)/2\), respectively. Both flanks at 18 are prime; the terminal center 27 is odd so the next flanks are even. This finite path does not transport primality in general. The 42 sandwich is \((41,43)\), and 20 is **not** a twin center, since its flanks are \(19,21\). It stays the aliquot/period label.

The same labels \(2,4,8\) also occur as actual **periods** of doubling at \(3,5,17\), via \(2^{1},2^{2},2^{4}\equiv-1\) at those primes. In particular the first flank at 18 carries the top dyadic period 8. The other flank clocks, including 42, are:
\[
\begin{array}{c|cc|cc}
\text{center}&\text{lower prime}&\text{upper prime}&
\operatorname{ord}_{\rm lower}(2)&\operatorname{ord}_{\rm upper}(2)\\ \hline
18&17&19&8&18\\
42&41&43&20&14
\end{array}
\]
At 19 the half-period 9 gives \(-1\), and division to period 6 or 2 fails. At 41 the half-period 10 gives \(-1\), and division to 4 fails. At 43 the half-period 7 gives \(-1\), so the period is 14 (not 2). Also
\[
 \Phi_{18}(2)=3\cdot19,\quad \operatorname{ord}_{27}(2)=18;\qquad
 \Phi_{20}(2)=5\cdot41,\quad \operatorname{ord}_{25}(2)=20 .
\]
Thus both larger period labels share the same typed birth: a new prime and a deeper level at an older prime. The mod-27 carry and mod-25 carry are not the mod-19 and mod-41 prime points themselves.

## 2. The two aliquot completions are uniquely paired in one rule

Let \(m=p^e q\), \(p,q\) distinct primes, \(e\ge2\). Ask for a prime \(\rho\) with \(\operatorname{ord}_\rho(2)=m\), and require the **aliquot-side label** \(\sigma(m)-1\) to be a positive integral multiple \(a\rho\) of that same prime. Finally ask that the extended integer \(m\rho\) satisfy the inherited \(F=U+S\) balance. Then the only possibilities are
\[
\begin{array}{c|c|c|c|c}
m&\rho&(\rho-1)/m&a&\sigma(m)\\ \hline
18&19&1&2&39\\
20&41&2&1&42
\end{array}
\]
In particular, 18 is not a failed square completion arbitrarily close to 20: it is the other possible allocation of the factor 2 between the order index and the aliquot selector.

Indeed write \(\rho=km+1\) by the order. The condition becomes \(\sigma(m)=akm+a+1\). The divisor-sum ratio is less than 3: if \(p=2\) use \((p/(p-1))(1+1/q)\le8/3\); if \(p\ge3\) use the bound \(9/4\). Thus \(ak=1\) or 2. The first would give \(\sigma(m)=m+2\), impossible since \(1,p,q\) are three proper divisors. So the difference \(\sigma(m)-2m\) must be 2 for \((a,k)=(1,2)\) or 3 for \((2,1)\). Also \(\rho>m\) so \(\rho\) is a genuinely new factor of \(m\), and the balance of \(p^e q\rho\) is equivalent to \(e=2\) by the earlier divisor count. For that exponent the difference is
\[
          \sigma(p^2q)-2p^2q=p^2+p+1-(p^2-p-1)q .
\]
For \(p\ge5\) it is already negative at \(q=2\). For \(p=3\) it is \(13-5q\), giving only 3 at \(q=2\). For \(p=2\) it is \(7-q\); the only odd prime \(q\) giving 2 or 3 is 5. Both orders are certified in the preceding section.

In the 18 row, \(342=18\cdot19\) has the same \(p^2qr\) divisor balance as \(820=20\cdot41\), but
\[
           \sigma(342)=39(19+1)=780 ,
       \qquad \sigma(820)=42(41+1)=42^2 .
\]
Also \(s(18)=21\), so \(\sigma(18\cdot19)=39\cdot20\) uses the other row's period as the added divisor factor. This is an exact asymmetric link, not an identity between the full divisor grids.

## 3. One clock cannot independently select the flank signs

For even periods \(h_i\) and sign pairs \(\{+1,-1\}\) on the corresponding doubling orbits, a shared power \(2^j\) preserves all sign pairs iff every \(h_i/2\mid j\). Let \(J=\operatorname{lcm}_i(h_i/2)\). At the first preserving tick \(J\), the \(i\)th pair flips iff \(J/(h_i/2)\) is odd, equivalently iff \(v_2(h_i)\) is **maximal** among the named periods. All other preserving ticks multiply that one pattern by the parity of the tick number. Proof: each sign pair is reached exactly at half-period multiples, and the odd part of each half-period divides the odd part of \(J\).

* At the \(18\) sandwich the first tick is \(36\) and only \(17\) flips. At the \(42\) sandwich it is \(70\) and only \(41\) flips.
* On both sandwiches at once the period vector is \((8,18,20,14)\); its lcm is \(2520\) and the first preserving tick is \(1260\). Only \(17\) flips. The mod-41 sheet sign which was active on its own sandwich has become locked by the deeper dyadic flank.
* On the literal dyadic periods \(2,4,8\) the first preserving tick is 4; it flips just the modulus-17 lane.

This is a synchronization obstruction only for **one shared exponent of 2**. Separate local multipliers can assign other signs; doing so changes the global comparison datum. It is the same \(2\)-primary seam visible when the selected real frame holds the two signs together.

## 4. An integral comparison that intertwines the actual finite return

For \(n\ge2\) let \(L_n=\ker(\sum:\mathbb Z^{\mathbb Z/n}\to\mathbb Z)\) with the Euclidean norm inherited from its named site basis, and let \(T_n\) be cyclic shift. For \(d\mid n,\ d\ge2\), write \(\Pi_{n,d}:L_n\to L_d\) for **summing over actual residue fibers** under \(\mathbb Z/n\to\mathbb Z/d\). It is onto, intertwines \(T_n,T_d\), and gives the commuting comparison square for \(I-T_n,I-T_d\). On cokernels \(\mathbb Z/n\to\mathbb Z/d\) it is ordinary reduction: the consecutive difference \(e_1-e_0\), a generator of the cyclotomic presentation, goes to the same marked difference. The adjoint \(\Pi_{n,d}^*\) repeats coordinates on fibers, and
\[
       \Pi_{n,d}\Pi_{n,d}^*=(n/d)I,\qquad
       \|\Pi_{n,d}\|=\|\Pi_{n,d}^*\|=\sqrt{n/d}.
\]
The norm assertion follows by Cauchy–Schwarz in each fiber, with equality on repeated zero-sum vectors; it does not choose new bases at either modulus.

If \(n>d\), there is **no integral shift-equivariant section**. Indeed any equivariant map \(s:L_d\to L_n\) has image fixed by \(T_n^d\), hence constant on fibers; the invariant lattice is exactly \(\Pi_{n,d}^* L_d\). It follows that \(\Pi_{n,d}s\) is divisible by \(n/d\). The smallest positive multiplier \(h\) for which \(\Pi_{n,d}s=hI\) is therefore precisely \(n/d\), attained by the adjoint. In particular \(8\to4\to2\) has two norm-\(\sqrt2\) reductions, each incurring an integral factor 2 on splitting, while the direct \(8\to2\) comparison has norm 2 and splitting factor 4. There is an honest intertwining return even though naive integral duality does not split. This advances the earlier bare Smith comparison: the map here keeps the marked action, but does not identify the two different torsion depths.

**One frame for 18 and 20.** Sharing one clock address \(x\) forces \(x\bmod18,\ x\bmod20\) to agree modulo 2, and all pairs with that property arise:
\[
    \mathbb Z/18\times_{\mathbb Z/2}\mathbb Z/20 \simeq\mathbb Z/180 .
\]
A smallest finite-return moving lattice carrying this cyclic multiplicity is \(L_4\oplus L_9\oplus L_5\), rank \(3+8+4=15\), by the finite-order rank theorem. Its arrows to \(L_2\oplus L_9\) and \(L_4\oplus L_5\) are respectively \(\Pi_{4,2}\oplus I\) and the indicated projection, of norms \(\sqrt2,1\). Both are actual integral shift intertwiners and read the common parity. Allowing the two parity labels to vary independently would require cokernel \(\mathbb Z/18\oplus\mathbb Z/20\simeq\mathbb Z/180\oplus\mathbb Z/2\). Among finite returns of order dividing 180 this costs at least **16** moving dimensions: the minimal polynomial still needs every prime-power factor for the cyclic exponent 180, and the determinant needs a third factor of 2, requiring at least one extra cyclotomic dimension. Adding a copy of \(L_2\) attains 16. Thus sharing the marked comparison really saves one integral dimension; it is not just writing an lcm instead of a product.

Keeping the full \(2,4,8\) tower along with 18 and 20 raises the common period to 360 and the sharp moving rank to \(7+8+4=19\); use \(L_8\oplus L_9\oplus L_5\) and the residue-fiber arrows above. If one also keeps both prime **flanks** of the 18 and 42 sandwiches, the combined period is 2520 and the same construction adds the \(L_7\) direction, giving moving rank 25. These are bounded-norm global arrows on the same finite integral carriers. Extending this residue-fiber calculation to actual elliptic comparison lattices would require an intrinsic shift or Frobenius and integral local descent, not a choice of a residue grid by its cardinality. No absolute shtuka or uniform arithmetic height bound is asserted.
