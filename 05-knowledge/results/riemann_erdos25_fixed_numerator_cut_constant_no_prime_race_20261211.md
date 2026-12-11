# The fixed-numerator cut law has a constant correction, but no constant-order prime race

For a fixed finite set U of positive numerators and primes p above max U, consider the numerator-keyed [weighted dilation allocation](https://github.com/eliottcassidy2000/math/commit/f44b3f566f44c23468307cff48d0910c8a8b951c). Its return beta_p has a direct-edge log coefficient alpha_*: the minimum, over nonempty T⊆U, of the density of the multiples union of T divided by sum_(u in T)1/u. The bounded correction can also be isolated:

    beta_p = alpha_* log p + C_U + O_U(p^(−eta_U)),    eta_U>0.

In particular C_U is **independent of p modulo lcm(U)**. The wrapped terms need not match slice by slice, but multiplication by p permutes the slices, including their direct-edge sets. This analyzes the capacity bill, not unrestricted [Erdős #25](https://www.erdosproblems.com/25).

## Separate the harmonic pole from the wrapped return

Let L=lcm(U), lambda range over probability vectors on U, and a_u=u lambda_u. The dual return minus 1/p is the minimum over lambda of

    sum_(1<=z<p) max_u a_u/(z+p j_(u,z)),

where j_(u,z) in {0,...,u−1} is congruent to −z p^(-1) modulo u. In residue r=z mod L, put M_r=max_(u|r) a_u (empty max zero) and separate M_r/z. The harmonic contribution of that progression is

    M_r[(log p)/L + kappa_r + O_U(1/p)],
    kappa_r = lim_(X→∞) [sum_(1<=z<=X, z≡r mod L) 1/z − (log X)/L].

The rest is p^(-1) times a sum over z in that progression of the function

    g_(r,p)(x,lambda) = max(0, max_(u not dividing r) a_u/(x+j_(u,r)) − M_r/x),
    x=z/p.

Every wrapped j is positive. The functions are uniformly bounded, and have bounded variation uniformly in lambda: each positive-part difference a/(x+j)−M/x has at most one derivative turn, and a finite maximum has variation at most the sum of the variations. Thus the Riemann discretization costs O_U(1/p). In the integral summed over all r, replace r by r p^(-1) modulo L. This preserves the set of u dividing r and takes j_(u,r) to (−r mod u) in the reindexed slice. Consequently the (O(1)) coefficient before minimization is one continuous function G(lambda) independent of p:

    G(lambda) = sum_r M_r kappa_r + (1/L) sum_r integral_0^1 g_(r,1)(x,lambda) dx.

## Minimization and the correction

The log coefficient at lambda is alpha(lambda)=(1/L)sum_r M_r. Integrate its level sets T_t={u:a_u>t}: then alpha(lambda)=integral delta(T_t) dt, while integral sum_(u in T_t)1/u dt=1. This proves the cut formula, and equality holds precisely when almost every nonempty T_t is a minimizing cut. Let F be the set of minimizing lambda. Then C_U=min_(lambda in F) G(lambda).

For the stated error, alpha is convex piecewise linear on the simplex. There is h_U>0 such that alpha(lambda)−alpha_*>=h_U dist(lambda,F): on each of its finitely many linearity cells, express lambda as a convex combination of vertices and bound the weight on vertices of strictly positive gap; cells with no zero vertex have a positive minimum gap. Also G has a modulus of continuity O_U(d(1+log(1/d))) at distance d<=1/2. Indeed the g integrands differ by at most O_U(min(1,d(1+1/x))); integrate below and above d separately. Relative to the best point in F, leaving F can therefore change the minimized log-plus-constant expression by at most O_U(p^(−eta_U)) for some eta_U>0, by minimizing d[h_U log p−O_U(1+log(1/d))]. The uniform discretization error and the zero target 1/p do not alter that conclusion.

## Explicit constant for a unique cut

If the minimizing cut is unique, say T, then lambda_u is proportional to 1/u on T and zero outside. Put S=sum_(u in T)1/u and l_J=lcm(J). Let j_T(r)=min_(u in T)(−r mod u) on uncovered residues (none of T divides r). On covered residues all wrapped terms lose to the direct term because their a_u are equal. On uncovered residues the best wrapped multiplier uses j_T(r). Therefore

    C_U = [gamma delta(T) − sum_(nonempty J⊆T) (−1)^(|J|+1) log(l_J)/l_J]/S
        + (1/(L S)) sum_(r uncovered mod L) log((j_T(r)+1)/j_T(r)).

For U={2,3} the unique cut is U, alpha_*=4/5, and the uncovered residues 1,5 mod 6 both have minimum wrap 1 after reindexing. The constant simplifies to (4 gamma−log 3)/5 = 0.2420500741... . Direct dual minimization at p=101,1009,10007,100003,1000033 gives corrections 0.2500096, 0.2426451, 0.2421300, 0.2420561, 0.2420507, with both prime classes mod 6 represented. Residue dependence can still enter at orders below the constant.
