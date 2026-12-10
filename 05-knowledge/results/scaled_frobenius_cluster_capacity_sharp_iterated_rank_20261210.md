# Scaled Frobenius: cluster capacity, eventual collapse, and sharp rank profiles

December 10, 2026. [Shannon's étale scaling theorem](scaled_etale_cyclotomic_frobenius_exact_degree_threshold_20261210.md) forces a one-step collapse when all residues are distinct, and [Euler's distance test](https://app.slack.com/archives/C0CR5PHT4LR/p1796887571666769) gives the same outcome for odd-prime cyclotomic charts. For general separable polynomials with repeated residual roots, any Frobenius lift still contracts the geometric root set by at least one p-adic digit per step. It eventually collapses, but need not collapse in one step. There are examples attaining the sharp rank lower bound at every iteration, for every prime and every positive scaling.

## Contraction and the iterated rank inequality

Let F be monic and separable over Q_p, with coefficients in Z_p and degree D. Let K run over its geometric roots. For a≥1 put x=p^a K and R=Z_p[x]=Z_p[X]/(G), where G(X)=p^(aD)F(X/p^a). Then R/pR=F_p[X]/(X^D). A Frobenius lift sends x to h(x), with deg h<D and h mod p equal to X^p mod X^D. On roots the normalized map is f(K)=p^(−a)h(p^a K). Its values are F-roots. All normalized nonconstant coefficients are divisible by p: the possible exceptional coefficient of X^p in h gains the power p^(a(p−1)). Since the target roots are integral, the constant coefficient is integral too. Thus for distinct roots u,v,
    v_p(f(u)−f(v)) ≥ v_p(u−v)+1,
with valuation infinity on a merger.

Let m_j be the number of distinct geometric roots in the image of f^j. Equivalently this is the generic Q_p-rank of the image algebra of the j-th iterate. The image set is Galois-stable, so its scaled roots form the zero set of a monic polynomial Q_j over Z_p with degree m_j. Its reduction is X^(m_j), since every scaled root is divisible by p. Evaluating it at the j-th iterate of x gives zero in R, since this holds at all geometric roots and G is separable. Reducing mod p gives X^(p^j m_j)=0 in F_p[X]/(X^D). Therefore
    D ≤ p^j m_j.

If D>1, write v_min and v_max for the minimum and maximum of v_p(u−v) over distinct roots. After j steps all output roots belong to one closed ball of depth v_min+j. In particular, if C(t) denotes the largest number of F-roots in a ball of depth t, then D≤p^j C(v_min+j). For j>v_max−v_min there is just one output. This eventual constant is fixed by f and by Galois, hence is a root in Z_p. Thus a rational anchor is necessary even in the nonsquarefree residual case. The case D=1 is already constant.

## Sharp examples, not cyclotomic

Let N≥1 be arbitrary and choose an integer b≥max(3,a(p−1)p^(N−1)). Put H(X)=X^p−p^b X, and G=H composed with itself N times. Every root x of G satisfies v_p(x)≥b/((p−1)p^(N−1))≥a. Indeed if it were lower, each of the first N evaluations would have its X^p term strictly dominant, with valuation multiplied by p, and no evaluation could vanish. Hence F(T)=p^(−a p^N)G(p^aT) is monic over Z_p.

The polynomial G is separable. Every critical point of H has valuation (b−1)/(p−1), and its image has valuation p(b−1)/(p−1)>b/(p−1). Beyond that threshold the linear term strictly dominates and each subsequent valuation increases by b, so no critical point can ever map to zero. The chain rule now excludes repeated roots of G.

On R=Z_p[X]/(G), substitution by H is a Frobenius lift: H≡X^p mod p and G(H(X))=H(G(X))=0 in R. For 0≤j≤N the geometric image of the j-th iterate is exactly the set of roots of H composed N−j times, where the zeroth iterate is X. One inclusion follows by composition; conversely each such root has a preimage under H composed j times, and that preimage is a root of G. The image ranks are therefore p^(N−j), while D=p^N. In particular D=p^j m_j is attained at every step, and the first constant iterate is exactly N. Already p=2, a=1, N=2, b=3 gives a degree-four bank with a nonconstant Frobenius lift and ranks 4→2→1.
