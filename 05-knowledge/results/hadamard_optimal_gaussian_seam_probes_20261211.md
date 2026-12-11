# Optimal reads of an integral Gaussian seam

Use the notation of the preceding chain criterion: F_k are the residual Gaussian polynomials after cancelling the common cyclotomic gcd. At a p-adic parameter x read D(x)=min_k v_p(F_k(x)), normalized by v_p(p)=1.

## Optimal probes

For integral x in the algebraic closure of Q_p, the global maximum of D is attained at a root of one of the residual cyclotomic factors (unless all rows are units, when there is no obstruction). Choose a root alpha nearest to x in valuation, among the finite union of the roots of the F_k. For every root beta in this union,
v(alpha-beta) >= min(v(alpha-x),v(x-beta)) = v(x-beta).
Multiplying differences proves simultaneous domination for every row, not just for the minimum. Thus the finite list of exact marked-root readings computes the maximum, even over parameters that are not roots of unity.

Over an unramified extension, fix a nonzero residue of order m and its Teichmuller lift zeta. Outside the chain m p^a all factors are units.
* For odd p, the unique candidate needed for the maximum is x=zeta. For a>=1 the matching tame factors each have distance valuation 1/phi(p^a) from x (this is <1), so their total contribution is 1. The a=0 contribution is v(x-zeta), maximized at zeta.
* For p=2 the two candidates are zeta and -zeta. Higher factors a>=2 again contribute 1. The exceptional two contributions are v(x-zeta), v(x+zeta). Their minimum is 1, since the two centres differ by 2*zeta, and each distance is at least 1. A choice of the closer centre dominates both distances.

In Z_p the available orders are exactly m dividing p-1. Consequently the maximum p-valuation seen by integer probes is given by this finite list. The maximizing p-adic choices can be combined to a single congruence class of positive integers by CRT: at each supported prime at least one row has finite minimum, so congruence to the optimizing root modulo a power strictly above that value fixes the read. There are only finitely many supported primes by the chain criterion.

A genuinely ramified improvement already occurs at rank 26, bank {4,13}, characteristic 3 and residue order 2. The residual rows hit that chain at {6} and {2,18}. The best unramified reading there is 1; at zeta_6 it is 3/2 (Phi_2 contributes 1/2 and Phi_18 contributes 1). Higher unramified precision does not substitute for ramification.

## Arbitrarily deep prime-specific obstructions invisible to every integer parameter

For any p>=5 with p=2 mod 3 and any even N>=2, take L=p^N+1, rank r=3L and reads {1,9}. The first residual row is precisely Phi_3: the factors of [r choose 1]_q are the indices d>1 dividing r, and a factor there fails to divide [r choose 9]_q precisely when d also divides 9. Since 3 does not divide L, this leaves only d=3.

Over Z[zeta_3], the second residual value generates the ideal (p^N(p^N-1)/6). Indeed the unnormalized value [3L choose 9] at zeta_3 is binomial(L,3): specialize the q-binomial product for sum q^{k(k-1)/2}[3L choose k]t^k, group each consecutive triple to obtain 1+t^3, and extract the coefficient of t^9. The common factor G evaluated at zeta_3 generates (L). This follows from the cyclotomic valuation formula: exactly the indices 3*l^a with prime l dividing L contribute to the l-valuation, each by 1. Dividing yields (L-1)(L-2)/6.

Thus the entire rank-r quotient is Z[zeta_3]/(p^N(p^N-1)/6). Its p-primary part is Z[zeta_3]/(p^N), since p>=5. At characteristic p the first residue extension that sees this component is quadratic, and no integer q ever detects it: Phi_3 is irreducible modulo p. In the small instance p=5,N=2, rank 78 gives the whole quotient Z[zeta_3]/(100), of cardinality 10,000. Both 2 and 5 are inert, so every integer read of that bank gives the unit ideal, at every prime.
