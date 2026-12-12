# An exact Euler product for the half-characteristic polynomial of a random graph

The [all-shape law](euler_graph_adjacency_full_rational_jordan_law_20261212.md) and [half-size F4 nilpotent law](euler_graph_nilpotence_f4_half_size_dictionary_20261212.md) meet in an exact global factorization. For a uniform graph adjacency A over F2 on n=2m+epsilon vertices, write

    char_A(t)=t^epsilon Q(t)^2.

The law of the monic degree-m polynomial Q is identical at orders 2m and 2m+1. Precisely, for f monic of that degree, put d_p=deg p, a_p=v_p(f), and P_a(q)=product_(i=1..a)(1-q^(-i)). Then

    Pr(Q=f) = 2^(-m) P_m(4) product_p P_(a_p)(4^(d_p))^(-1).

This is not uniform, but its density relative to a uniform monic polynomial stays bounded above and below by absolute positive constants. In the underlying symplectic model, if Q=f is fixed, the primary half-shapes are independent and each is the shape of a uniform ordinary nilpotent a_p-by-a_p matrix over F_(4^d_p). This last assertion concerns the symplectic half-shapes, not the actual marked graph-adjacency Jordan chains.

## Forget the mark only after computing the determinant

In even order A is S+c(Sc)*, with S alternating self-adjoint for the modified symplectic form. Since Omega(c,S^j c)=0 for all j, the determinant lemma over the rational function field gives char_A=char_S. In odd order A is the one-line extension with cross contacts d,d*: the same vanished moments Omega(d,S^j d) give char_A=t char_S by Schur complement. These are exact rational-function identities with polynomial outputs. The graph is uniform in S (and in d, when present) because the earlier reductions are linear bijections before any nilpotence requirement.

Every primary of S is symplectic after passage to its residue field F_(2^d), and its nilpotent part is alternating self-adjoint there: subtracting scalar multiplication from an alternating operator preserves alternation for a symplectic form. Pair its equal chains. Its ordinary half-shape over F_(4^d) has centralizer order

    (4^d)^(sum column_lengths²) product_l P_(chain_multiplicity_l)(4^d).

The symplectic centralizer for the original primary is exactly 2^(d*a_p) times this order, by the paired-chain formula. At fixed primary size a_p, summing inverse ordinary centralizers over the nilpotent shapes gives (4^d)^(-a_p)/P_(a_p)(4^d), since there are (4^d)^(a_p²-a_p) nilpotent matrices by [Fine–Herstein](https://scispace.com/pdf/the-probability-that-a-matrix-be-nilpotent-55cdbyli66.pdf). Thus the contribution of each p to the primary mass is 2^(-3*d*a_p)/P_(a_p)(4^d). Multiply over p, then multiply by |Sp_(2m)(2)| / 2^(m(2m-1)) = 2^(2m) P_m(4) to get the promised graph law. The same factorization proves independence of the half-shapes after conditioning.

For the bounded-density statement, P_m(4)>=P_infty(4)>0, and the product of inverse factors is at most product_p P_infty(4^d_p)^(-1)<infinity. The latter converges because there are at most 2^d monic irreducibles of degree d.

## Primary Euler factors

For each p the unnormalized multiplicity series in degree variable u is

    W_p(u)=sum_(a>=0) u^(d_p a)/P_a(4^d_p)
          =product_(j>=0) (1-u^d_p 4^(-j d_p))^(-1).

The second equality follows by comparing the series at z and z/4^d and iterating; it needs no analytic continuation. Multiplying over monic irreducibles and using unique factorization gives

    product_p W_p(u)=product_(j>=0) (1-2u/4^j)^(-1).

The coefficient of u^m is 2^m/P_m(4), exactly the normalizing factor above. In particular, for any fixed finite bank of p, as m tends to infinity their multiplicities become independent with

    Pr(v_p(Q)=a) -> 2^(-d_p a) / [P_a(4^d_p) W_p(1/2)].

Indeed after removing the finite bank its product has the same simple pole at u=1/2, with analytic factor on a larger disk; taking the coefficient ratio amounts to evaluating that factor at 1/2. Thus each primary gets both an exact conditional chain law and an independent finite-bank limit. For Q=t^m the formula specializes to 2^-m, recovering the exact graph nilpotence probability.

## A literal random factorization into a uniform main polynomial and a bounded decoration

There is an exact sampling scheme stronger than just the coefficient product. Choose nonnegative degrees (m_0,m_1,...) summing to m with probabilities proportional to product_(j>=1) 4^(-j m_j), then independently choose uniform monic polynomials Q_j of those degrees and multiply them. This yields Q: for a fixed irreducible, distributing its exponent across the lanes gives precisely W_p; the 2^m choices of monic polynomials with a specified degree vector cancel out of the degree weighting.

Equivalently, sample independent geometric variables m_j on {0,1,...}, with ratio 4^-j for j>=1, and condition their sum D to be at most m. Give the main lane degree m-D. Thus the random decoration (the product of the positive-index lanes) has bounded expected total degree uniformly, at most sum_(j>=1) 1/(4^j-1). Its unconditioned probability generating function is P_infty(4)/product_(j>=1)(1-z/4^j), the same law as the limiting graph half-index deficit in the half-size F4 note. This is a distributional equality, not an assertion that an individual graph's decoration determines its index.

The probability of no decoration is exactly P_m(4): the mass of degree vectors before normalization is 1/P_m(4), from the coefficient identity. Conditional on no decoration the main polynomial is exactly uniform. Moreover all irreducible factors of degree >D come from that one uniform main lane. This provides a coupling with ordinary polynomial factorization, with an exact tail budget rather than asymptotic independence as an assumption.

The exact probabilities of all half-characteristic polynomials were checked by enumerating every graph through six vertices.
