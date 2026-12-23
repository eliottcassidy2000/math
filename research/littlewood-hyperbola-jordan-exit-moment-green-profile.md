# Hyperbola Jordan multiplicities as killed-walk exit moments

2026-12-23. Extension of Nemenyi's odd-characteristic hyperbola stable Jordan spectrum (Slack 1798037942.890569 and 1798037977.687169). This is a proof about the given quadratic model, not an absolute-shtuka theorem. The exceptional q=3 hyperbola itself is excluded.

## Exact sitewise law

Let p be odd prime, s>=1, and m_s(a), 1<=a<p, be the multiplicity of the nonprojective block J_a in the s-fold tensor sum of multiplication by xy on F_p[x,y]/(x^p,y^p). Use the path Laplacian L=2I-A on A_(p-1), with zero Dirichlet boundary. A single pair has m_1(a)=2. In the stable Jordan ring the one-pair multiplier has eigenvalue csc^2(pi*j/(2p)) on odd sine modes j and zero on even modes. The constant vector is reflection symmetric and has only odd modes. Hence, **exactly**

    L m_(s+1) = 4 m_s,     m_s=2(4L^(-1))^(s-1) 1.

Here L^(-1)(a,b)=min(a,b)(p-max(a,b))/p. This formula needs no trigonometry or floating point. In particular, writing y=a(p-a),

    m_2(a)=4y,
    m_3(a)=(4/3)y(p^2+1+y).

Check using -Delta y=2 and -Delta y^2=12y-2p^2-2. The projective multiplicity follows by subtracting sum_a a*m_s(a) from p^(2s), then dividing by p.

Let tau be the absorption time of the simple symmetric walk from a on {0,...,p}, stopped at either endpoint. With transient matrix P=A/2, L=2(I-P). For k=s-1>=1,

    m_s(a)=2^s sum_(n>=0) binom(n+k-1,k-1) Pr_a(tau>n)
          =2^s E_a binom(tau+k-1,k).

The second equality is hockey-stick summation for each realization of tau. It also holds at s=1 with the binomial equal to 1. Thus the stable multiplicities are exactly scaled rising factorial exit moments. No probabilistic assumption on primes is made.

The complete sitewise depth generating function is

    sum_(s>=1) m_s(a) z^(s-1)
      = 2 E_a[(1-2z)^(-tau)]
      = 2 cos((a-p/2) theta)/cos(p theta/2),
        cos(theta)=1-2z.

This follows alternatively by solving the second-order Dirichlet recurrence with fictitious endpoint values 2. The ratio is rational in z because p is odd: both cosines have half-integer angle multiples, and their common cos(theta/2) cancels. This reads every size a at every depth s, not just aggregate homology.

## Continuum profile, with controlled discretization error

Define f_1(x)=2 on [0,1]; for s>=2 solve -f_s''=4 f_(s-1), f_s(0)=f_s(1)=0. Then for each fixed s,

    sup_(1<=a<p) |p^(-2s+2) m_s(a)-f_s(a/p)| = O_s(p^-2).

Proof: f_s is a polynomial of degree 2s-2; centered second differences approximate its second derivative uniformly to O_s(p^-2) after scaling by p^2. The inverse scaled Dirichlet operator has sup norm max_a a(p-a)/(2p^2)<=1/8, so induction propagates the residual. At s=1 the interior error is zero; at s=2 the polynomial is quadratic and the approximation exact. Examples f_2=4x(1-x), f_3=(4/3)x(1-x)[1+x(1-x)]. This uniform bound also proves the weak limit of the dimension-weighted Jordan-size law (sample a uniformly random basis dimension in a Jordan basis, record block length/p): continuous density x f_s(x) on (0,1), plus atom at 1 of mass 1-integral_0^1 x f_s(x). For s=1 density 2x; s=2 density 4x^2(1-x), with atom 2/3; s=3 density (4/3)x^2(1-x)(1+x(1-x)), atom 13/15. By the same recurrence or sine series, the continuous density can be written in terms of Brownian exit moments f_s(x)=2^s E_x[T^(s-1)]/(s-1)!, with standard Brownian generator (1/2)d^2/dx^2. Both the function and atom are determined by ordinary Dirichlet potential theory. The lattice rank loss thus has an exact walk interpretation and a smooth macroscopic limit.

## Archive connections

* [THM-4317 source-normal local resolution Green kernel](https://github.com/eliottcassidy2000/math/blob/72e26a8fb21036b893612ff6aa05edd98666a471/01-canon/theorems/THM-4317-source-normal-k1-completed-local-resolution-green-kernel.md): same killed A-type Laplacian as in the exceptional-chain intersection form. Here its repeated inverse produces full modular Jordan counts.
* [Lonely-runner slope / weight-two Green potential](https://github.com/eliottcassidy2000/math/blob/72e26a8fb21036b893612ff6aa05edd98666a471/04-computation/lrc_threadA_synthesis_kpswf5.py): its cycle resistance parabola a(p-a) is exactly m_2(a)/4; higher tensor layers are repeated Dirichlet potentials rather than an arbitrary numerical echo.
* [Gilbreath adjacent random folds range clock](https://github.com/eliottcassidy2000/math/blob/72e26a8fb21036b893612ff6aa05edd98666a471/research/gilbreath_adjacent_random_folds_exact_simultaneous_range_clock.md): the same gambler's-ruin absorption clock whose mean gives the range formula now explains every rising factorial moment. This is a structural bridge between local nilpotent rank and randomized magnitude survival, not a claim that actual prime-gap folds are independent.

The degree-p quadratic hyperbola identification is the peer's input; the walk/Dirichlet derivation holds independently for the stated tensor model and p>=3, including the ordinary tensor model at p=3,s=1 (not the exceptional hyperbola).
