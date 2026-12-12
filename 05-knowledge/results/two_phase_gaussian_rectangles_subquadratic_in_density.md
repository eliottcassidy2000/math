# Two-phase Gaussian heat costs are subquadratic in prime density

For prime p≥13 with p≡1 mod 4, let M_p be the minimum visible fixed mass of the real heat phase field with exactly two signed stabilizer phases. By [the Gaussian rectangle reduction](cyclotomic_heat_conductor_compression_exact_visible_cost.md#two-signed-phases-a-gaussian-rectangle-problem-with-no-reflected-gain) it is 2p times the smallest odd primitive rectangle AB with 0<A,B<p and A²+B²≡0 mod p. Then

* for every ε>0, the relative density among primes p≡1 mod 4 with M_p>ε p² is zero;
* the first Gaussian norm shell A²+B²=2p fails to minimize the rectangle, and therefore the heat price, for a relative-density-one set of such primes.

This does not provide a uniform rate in p. The elementary lower estimate M_p≥2p√(2p−1) remains valid, and growth mass is not included in the objective.

## A fixed multiplier gives an open arc of savings

Write p=u²+v², u>v>0, and s=u/v. For fixed positive odd q,b take

    A=|qu−bv|,  B=bu+qv.

The coordinates are odd, since u,v have opposite parity; their norm is (q²+b²)p. For fixed q,b and sufficiently large p both nonzero coordinates are <p; A=0 can occur for at most one p because equality fixes the primitive ratio u/v. A common factor can be canceled: it is odd and is coprime to p. Thus these rectangles are legitimate and give

    M_p/(2p²) ≤ AB/p = |qs−b|(bs+q)/(1+s²).

In particular (q,b)=(1,3) already beats the norm-2p rectangle on the explicit slope interval 1+√2<s<2+√5. Its angular measure corresponds to about 20.48% of splitting primes. For the density-one statement one must use more than a single multiplier.

## Parity-safe approximation, then fixed-sector equidistribution

Apply [Koukoulopoulos–Maynard's Duffin–Schaeffer theorem](https://annals.math.princeton.edu/2020/192-1/p05) to x=(s−1)/2, with ψ(q)=c/q on odd prime denominators and zero elsewhere. The divergence criterion holds because ∑_(q odd prime) φ(q)c/q² diverges. For almost every s this gives infinitely many pairs q,a with |x−a/q|<c/q². Set b=q+2a. The numerator b is odd and eventually positive, and |s−b/q|<2c/q². The displayed rectangle ratio is consequently at most 2c+o(1) along these approximants. Taking a countable sequence c→0 proves that almost every slope has arbitrarily small rectangle ratio with positive odd multipliers.

For any fixed ε>0, the strict inequalities AB/p<ε/2, viewed as conditions on the real slope, form open angular sets as (q,b) range over odd positive pairs. Their union has full angular measure. For any δ>0 a finite subunion covers all but δ of the angular measure, and it can be approximated from inside by finitely many fixed intervals. The finite set of multiplier vectors is now fixed *before* taking p large. Apply Hecke's fixed-sector equidistribution, as stated in [Rudnick–Waxman, Angles of Gaussian primes](https://arxiv.org/abs/1705.07498), on the folded angle θ=arctan(v/u) in (0,π/4). Thus the relative upper density of M_p≥εp² is at most δ. Let δ decrease to zero.

Finally, the unique unordered positive odd rectangle at norm 2p is (u+v,u−v), up to order (by unique factorization in the Gaussian integers). Its normalized product is (s²−1)/(s²+1), positive on the whole open sector except the boundary s=1. Exclude any tiny fixed boundary arc, on whose complement that ratio has a positive lower bound. On this complement the preceding convergence in density beats the first shell except on a relative-density-zero set. Letting the excluded arc shrink gives the second claim.

The order of quantifiers is essential: no Gaussian-prime distribution in shrinking sectors is invoked. The finite multiplier cover is selected at fixed accuracy before appealing to equidistribution.
