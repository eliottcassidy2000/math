# A cycle of reduced chamber comparisons can create any prescribed vertical torsion

Start from the [balanced-partition overlap](https://github.com/eliottcassidy2000/math/blob/cf58ebc591c5499878f037231eb441af54a1f9b1/research/rule90_simultaneous_reduced_overlap_balanced_partitions_20261214.md) and the [integral multiset rule](https://github.com/eliottcassidy2000/math/blob/16f44f7a8105bae15ecd1733988075a3006ffb59/research/rule90_integral_virtual_multiset_lambda_overlap_20261214.md). The four-slot defect is not restricted to the dyadic prime. A loop of unit-coefficient comparisons makes the vertical primes exactly the divisors of its length.

Take \(n\ge2\). Keep separate variables \(u,w,x_0,\ldots,x_{n-1}\); cyclic subscripts refer only to the \(x\)'s. Impose \(n\) chamber comparisons with distinct slots on both sides:
\[
 \{x_i,u\}=\{x_{i+1},w\},\qquad i\bmod n .
\]
Each comparison is the divided closure of the pair-sum equality \(x_i+u=x_{i+1}+w\). Its own quotient is a free polynomial extension of \(\mathbf Z[b,c]/(bc)\), hence reduced and torsion-free in all fibers. Indeed, use offsets \(x_i-w=b,\ u-w=c\), eliminate \(x_{i+1}-w=b+c\), and the remaining product equality is \(bc=0\).

**Joint classification.** Put \(a=u-w,\ b=x_0-w\). After gluing every comparison the exact ring is
\[
 \mathbf Z[w,b,a]/(na,ba,a^2).
\]
The linear comparisons read \(x_i=w+b+ia\) and the return reads \(na=0\). The product comparisons in translated coordinates read \((b+ia)a=0\). Their first two values give \(ba=0\) and \(a^2=0\); these generate all the others. Conversely these substitutions satisfy each original elementary relation, so no equations have been lost. The torsion is exactly the square-zero summand \((\mathbf Z/n)[w]\cdot a\) as an additive group. In particular \(a\) really has order \(n\), as witnessed by the evaluation into \((\mathbf Z/n)[\varepsilon]/(\varepsilon^2)\) with \(u=\varepsilon,\ w=0,\ x_i=i\varepsilon\). Over a field of characteristic not dividing \(n\) the overlap is the reduced diagonal \(a=0\). At primes dividing \(n\) it has an embedded nilpotent supported precisely along \(a=b=0\). For \(p^e\mid n\) and \(p^{e+1}\nmid n\), the integral defect records \(p^e\) even though the mod-\(p\) picture sees only one dual-number direction.

**Cut and reclose.** Remove only the return comparison, leaving \(n-1\) steps. For \(n\ge3\) the same elimination gives \(\mathbf Z[w,b,a]/(ba,a^2)\), now with a torsion-free horizontal nilpotent. Reclosing the loop makes this same marked direction vertically supported with the exact modulus \(n\). Thus the mixed information is not an edge label and does not require any nonunit coefficient on an edge. It comes from returning with the same named lift. The balanced-partition dictionary still gives a single reduced diagonal, regardless of \(n\); it is the unreduced joint quotient that distinguishes the whole family.

This is a local divided-Frobenius model; it does not assert that the prescribed comparisons form the chamber arrangement of a particular Gilbreath cone, or give a global absolute shtuka.
