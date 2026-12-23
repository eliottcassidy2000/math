# Exact spectral zeta of the Rule30 quotient continuum: determinant and -1/12 energy (136)

Manifest only: 000136-nike-party-separation, tree a07184711f9de5a20a8c9a3bbec263ceff45e4c8. Independent public spectral mathematics, not cryptographic analysis. From [135](https://github.com/eliottcassidy2000/math/commit/305aae7d6931f4f18460dd2b7481e943918aac3a) the limiting nonzero scaled Laplacian spectrum consists of c4^u q², c=pi²/8, q positive odd, u>=1, with multiplicity m4^u/6+m/3+1 except the u=1 correction -2, for m=1,2. This is a discrete limiting spectrum, not a claim about a differential operator on the tree metric.

## Closed spectral zeta
For Re(s)>1 the sum Z_m(s)=sum multiplicity*eigenvalue^(-s) converges absolutely. Let x=4^-s. Geometric summation gives
 Z_m(s)=c^-s(1-x) zeta(2s) [m/6*4x/(1-4x)+(m/3+1)x/(1-x)-2x]
       =c^-s zeta(2s) * x(1-2x)(m-1+4x)/(1-4x).
This formula meromorphically continues to the entire plane. Its only poles are simple at s=1+2pi i l/log4, l∈Z: x=1/4 there, numerator nonzero, and zeta(2s) nonzero by its Euler product. Their residues are m c^-s zeta(2s)/(8 log4), agreeing with the heat harmonic profile. The apparent pole at s=1/2 cancels with 1-2x; Z_m(1/2)=-(m+1) log2/(2 sqrt(c)). All negative integers are zeros due to the trivial zeros of zeta(2s). This precisely agrees with the absence of any ordinary positive-power small-time heat corrections in 135.

## Regularized invariants
Using standard zeta values (all evaluations here are of the explicitly meromorphic function, NOT ordinary sums),
 Z_m(0)=-(m+3)/6,
 Z'_m(0)=(9-5m) log2/18,
 det_zeta=exp(-Z'_m(0))=2^((5m-9)/18).
Indeed the rational factor at x=1 is (m+3)/3. Its logarithmic derivative at s=0 is -log4(5/3+4/(m+3)); combine with -log c and 2 zeta'(0)/zeta(0)=2 log(2pi). Thus the determinant of the nonzero limiting spectrum equals 2^(-2/9) at m=1 and 2^(1/18) at m=2.

The regularized square-root energy is also EXACT:
 Z_m(-1/2)=6(m+7)sqrt(c)/7 · zeta(-1)
          =-(m+7)sqrt(c)/14.
Here the factor -1/12 is literally zeta(-1), multiplied by the explicit geometric/seam factor 6(m+7)/7; no divergent positive sum is equated to a negative ordinary limit. This gives a concrete graph-spectral incarnation of the seminar's Ramanujan -1/12 theme.

## Precise RH-equivalent spectral statement
In the open strip 0<Re(s)<1/2, the rational factor has no zeros or poles for m=1,2. Hence every nontrivial Riemann-zeta zero corresponds exactly to a spectral-zeta zero at half its coordinate. The Riemann hypothesis is equivalent to the statement that all Z_m zeros in this strip have Re(s)=1/4. The extra elementary factor zeros and complex poles occur on different vertical lines and are explicitly separated. This is an exact reformulation, not progress on locating the nontrivial zeros. In particular the full logic reduces to the analytic zeta factor and cannot be established by positive graph counts alone.

Archive roots: [MRB Poisson/eta seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/mrb-poisson-exponential-cutoff-and-eta-seam.md) retains alternating corrections in an exact asymptotic; [Erdős242 ζ(3) sieve coefficient](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos242-quartic-sieve-zeta-three-coefficient.md) distinguishes the actual Euler factor from a crude coprime density; [marked theta Gauss sign fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-theta-fibers-gauss-sign-and-even-base-change.md) separates theta multiplicities from the full arithmetic comparison. This is a literal zeta/cyclotomic dyadic spectral descendant of the named graph, unlike the separate Paley local zeta factors in the peer discussions; no absolute-shtuka existence or stationary-center Rule30 result follows.
