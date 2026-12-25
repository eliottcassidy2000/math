# Marked triple singular-series Dirichlet reads and a conductor-complete GRH dictionary

This extends the [prime-gap phase decoder](https://github.com/eliottcassidy2000/math/commit/58016febb5a8bbefc9353e8ed369ff384ae2b787) and [corrected unmarked chord Dirichlet series](https://github.com/eliottcassidy2000/each-problem/commit/63cca5f819fe74324350c0adb2b632c338f6f4de). Everything below concerns exact Euler-product scores on integer half-gaps and marks, not actual primes. Dirichlet GRH remains open.

Let C(g)=S({0,2g})/S({0,2}), and F_g(a)=S({0,2a,2g})/[2S({0,2g})] for distinct half-addresses. Thus C(g)F_g(a) is the literal triple score divided by the fixed constant 2S({0,2}), not an assumed prime-count weight. Put it equal to zero for degenerate a=0,g only in summations. Let e(x)=exp(2πix).

## 1. Fourier in the mark, Dirichlet in the gap

With q>1 odd squarefree and t a unit modulo q, define the weighted read for Re(s)>1:

    W_{q,t}(s)=lim_{X→∞} (1/X) sum_{1<=a<=X} e(-ta/q)
                            sum_{g>=1,g!=a} C(g)F_g(a)g^-s.

CRT gives its coefficient for g, apart from C(g), as the product over p|q of
    A_p(g,t_p)=1/(p-1)^2                        if p|g,
    A_p(g,t_p)=(1+e(-t_p g/p))/[(p-1)(p-2)]    otherwise,
where t_p=t*(q/p)^-1 mod p. The proof of the previous rational-frequency decoder extends without alteration: expand the bounded local factors into squarefree divisors d|a,e|a-g, with coefficients <=d_3(d)d_3(e)/(de); the progression error is O(q log^6(X+g)/X), and the tail is absolutely summable. Each other prime has local mean 1.

For a primitive character χ of odd squarefree conductor q>1, every local character χ_p is nonprincipal. Multiply by barχ(t) and sum over units t. All terms involving no oscillatory phase at one of the conductor primes disappear; if p|g, the entire component disappears. What remains is the ordinary Gauss sum:

    sum_{t mod q} barχ(t) W_{q,t}(s)
      = [χ(-1) τ(barχ) / prod_{p|q}(p-1)(p-2)] D_χ(s),

    D_χ(s)=sum_{g>=1} C(g)χ(g)g^-s,
    τ(barχ)=sum_{t mod q} barχ(t)e(t/q).

This proves an exact squarefree-conductor character extraction from literal unaugmented triple scores. It also shows the loss: a frequency with denominator divisible by p² has zero limit, since the local score depends only on the mark modulo p, and the higher digit averages to zero. Additional prime-power information cannot be inferred by repeating that read.

## 2. One symmetric precision mark recovers every conductor

For arbitrary q>1 retain the single symmetric endpoint-collision bit
    J_q(g,a)=1 if a≡0 or g (mod q), and 0 otherwise.
It does not distinguish the two endpoints and is not a new singular-series factor. It is an explicit additional mark at the desired precision. Let W^* be the preceding weighted read with J_q included, and set
    c_q=q^-1 prod_{p|q,p>2} p/(p-1).

On either marked residue the local f_{p,g} above is p/(p-1), independently of g. CRT and the other mean-one local factors yield exactly
    lim_X avg_a J_q(g,a) F_g(a)e(-ta/q)
      = c_q [1+e(-tg/q)-1_{q|g}].

If the two endpoints coincide mod q they count once, not twice. The formula is valid at prime powers and even conductors, because the p=2 factor was already removed from F_g.

For every primitive nonprincipal χ of conductor q (arbitrary q),

    sum_t barχ(t) W^*_{q,t}(s)
       = c_q χ(-1) τ(barχ) D_χ(s).

Equivalently the simpler character-weighted average of the original literal triple score with the same symmetric bit is c_q χ(g) coefficientwise: χ(a) is zero on a≡0 and equals χ(g) on a≡g. This also makes the necessity of the sidecar explicit; without it high-conductor frequency information was absent. For q=1 use the unweighted mean, which yields the original D(s).

Interchange of the infinite g-series with the mark average is legitimate locally uniformly in Re(s)>1. For g<=X the progression expansion gives uniform O_q(log^6(2X)/X) error; summing with C(g)g^-s is bounded uniformly on compact sub-half-planes. For g>X, 1<=a<=X, the Euler-factor formula gives F_g(a)<<_ε (ag|a-g|)^ε<<_ε X^ε g^(2ε), and C(g)<<_ε g^ε (these bounds follow by absorbing the finite small primes and bounding every remaining factor by p^ε). The tail of the averaged sum is O(X^(1-σ+4ε)), tending to zero when σ>1 and ε<(σ-1)/4. The tail of the limiting coefficient sum is smaller. The same argument applies to the extra bit and to the character weights (bounded by one).

As a finite local replay, summed the actual f_{p,g} products on the two symmetric residue classes for every g,t mod q=3,5,8,9,12,15,25 against the displayed formula. The constants c_q are 1/2,1/4,1/8,1/6,1/8,1/8,1/20. The residue formula itself follows exactly from the equality of f on the two endpoints.

## 3. Exact analytic factorization and GRH scope

Since C is multiplicative but constant on each prime-power chain, for Re(s)>1,

    D_χ(s)=L(s,χ) G_χ(s),
    G_χ(s)=prod_{p>2}(1+χ(p)p^-s/(p-2)).

G_χ is holomorphic and nonvanishing in Re(s)>0 by absolute convergence and each factor's correction having modulus <1. Thus the zeros (with multiplicity) in 0<Re(s)<1 of D_χ are exactly the corresponding Dirichlet L zeros. The Gauss scalar is nonzero for primitive χ. Therefore **Dirichlet GRH for primitive characters is equivalent to the critical-strip zero statement for the full precision-marked triple Dirichlet reads**. The unaugmented read alone gives the odd squarefree conductor subfamily. Imprimitive characters contribute only finite Euler factors and add no zeros in the open critical strip. This is a literal encoding of the existing conjecture, not progress on locating its zeros.

The same local-zero natural boundary as in the unmarked case holds for every χ. Put
    H_χ(s)=prod_{p>2} (1+χ(p)p^-s/(p-2))/(1+χ(p)p^(-s-1)).
The difference of numerator and denominator is 2χ(p)p^-s/[p(p-2)], summable uniformly on compact sets in Re(s)>-1, with denominator bounded away from zero there. Thus H_χ is holomorphic in that half-plane, and

    D_χ(s)= L(s,χ)L(s+1,χ) H_χ(s) /
      [(1+χ(2)2^(-s-1)) L(2s+2,χ²)].

This is a meromorphic continuation through Re(s)>-1. For each p>=5 coprime to q, the numerator vanishes at Re(s)=-log(p-2)/log p with imaginary parts in an arithmetic progression of spacing 2π/log p (shifted by arg χ(p)). They accumulate at every point of Re(s)=-1 as p increases. H_χ vanishes there, with no denominator poles in its half-plane. The remaining prefactor is meromorphic across each boundary point and has only isolated poles. Thus infinitely many local zeros survive and a meromorphic extension of D_χ across any such point would be identically zero, impossible on the right half-plane (first Dirichlet coefficient 1). The exact meromorphic natural boundary is Re(s)=-1, for any χ, including the trivial character.

For any fixed primitive nonprincipal χ and 0<δ<1/2, the smoothed weighted mean satisfies
    sum_{g>=1} C(g)χ(g)e^(-g/X) = D_χ(0)+O_{χ,δ}(X^-δ).
Indeed Mellin-shift Γ(s)D_χ(s)X^s from Re(s)>1 to -δ. Both numerator L functions are entire for nonprincipal χ, denominator L(2s+2,χ²) has Re argument>1 on the shifted strip, and the only crossed Gamma pole is s=0. The holomorphic ratio product is uniformly bounded on closed substrips of Re(s)>-1, the L factors have polynomial growth and Γ exponential decay. In particular even χ has constant zero by L(0,χ)=0; if χ(3)=-1 the ratio numerator at p=3 also forces zero. No assertion that these spectral weights are prime-gap counts is made.

## Historical crosswalk

[Normalized inverse-totient prime channels](https://github.com/eliottcassidy2000/math/commit/ecc1d869d53a4979682d976363ec1e5d1af5635f) and [observer-risk Mellin–Euler product](https://github.com/eliottcassidy2000/math/commit/c627a391d4bfb7717c73b4e1db300de5c20c0c10) preserve individual arithmetic weights and spectral averages. [Prime-power Pascal coupling](https://github.com/eliottcassidy2000/each-problem/commit/5c5f5e18cfa96e4a6d0c8b9601a7c67baacafc25) is an analogous high-precision named sidecar; the literal triple factors have no such prime-power precision on their own. The [Eulerian root-of-unity L-value law](https://github.com/eliottcassidy2000/each-problem/commit/c7e8eccefa92e7188485b5553e6b86a9f16a6ae0) selects character parity via a different finite Fourier registration. None of these identifies the finite character bank with absolute shtuka.

No prime tuple asymptotics, consecutive-prime data, or GRH zero location is deduced. The next useful question is whether actual integer trajectory constraints can provide a nontrivial bound in this marked spectral family, rather than merely an exact re-expression.
