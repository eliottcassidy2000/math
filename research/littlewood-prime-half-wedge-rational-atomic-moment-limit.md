# Prime half-wedge fourth-moment limit: 35/4352 and the complete rational atomic spectrum

Weil's finite Fermat wedge fourth chirality values have an exact universal large-prime limit. For every odd prime p put h=(p−1)/2, H={1,...,h}, and on F_p* let

    N(c)=# {x∈H : cx∈H},
    P(c)=# {x∈H : c/x∈H},
    Δ_r=Σ_c (N(c)^r−P(c)^r).

Then

    Δ_4 / p^4 → 35/4352 = .0080422794117647...,

with error O(p^(-3/16)+p^(-1)log^8 p). This is not restricted to Fermat primes or any congruence class.

## Signed read and inverse-vs-linear contrast

Set s(x)=1 on H, −1 on −H, s(0)=0; define normalized linear and hyperbola correlations

    L_p(c)=p^(-1) Σ_x s(x)s(cx),
    B_p(c)=p^(-1) Σ_(x≠0) s(x)s(c/x).

Then N(c)=h/2+p L_p(c)/4, P(c)=h/2+p B_p(c)/4. Both centered distributions change sign under c→−c. Their second moments are equal by Parseval on the multiplicative group: linear correlation and convolution have equal squared Fourier magnitudes. Hence raw moments through order3 agree and

    Δ_4/p^4=(Σ L_p(c)^4−Σ B_p(c)^4)/256.

Let f_p(k)=p^(-1)Σ_x s(x)e^(−2πikx/p), indexed by the least absolute nonzero representatives −h,...,h. Geometric sums give |f_p(k)|≤1/|k| (using sin π|k|/p≥2|k|/p), and f_p(0)=0. Thus ||f_p||_1=O(log p).

Expand B_p by additive Fourier inversion. For nonzero k,l its inner exponential sum is K(k,lc;p)=Σ_(x≠0) e_p(kx+lc/x). The classical [Weil 1948 exponential-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) yields |K|≤2√p, so ||B_p||∞≪log²p/√p. In particular Σ B_p^4≪p^(-1)log^8p. The inversion observer flattens at the p-normalized scale.

## Linear correlation is a multiplicative convolution of additive Fourier coefficients

Parseval gives L_p(c)=Σ_k f_p(k) conjugate(f_p(kc)) (replace c by inverse if using the opposite convention; moment sum unchanged). Treat f_p as a function on F_p*, with counting norms. For every fixed r>1 set q=2r/(r+1), so Young's inequality gives ||correlation(f,g)||_r≤||f||_q ||g||_q. Since q>1, the Fourier coefficient bounds give a uniform q-norm and tail

    ||f_p restricted to |k|>M||_q ≪_r M^(-(r−1)/(2r)).

Thus the entire r-norm of the correlation can be approximated by the finite low-frequency bank, uniformly in p. No assumption of random multiplicative residues is made.

For fixed k as p→∞, f_p(k)→f(k), the usual additive Fourier coefficient of sign(sin(2πt)) on the circle: f(k)=2/(π i k) for odd nonzero k and zero for nonzero even k. The Riemann-sum error is O((|k|+1)/p), by the two smooth half-intervals and their boundary jumps.

Truncate both f_p and f at |k|≤M. If 2M²<p, two different reduced rational ratios a/b of numerator and denominator bounded by M cannot alias mod p. For each rational ratio a/b (a signed nonzero, b>0, gcd(|a|,b)=1), the finite multiplicative correlation is exactly the sum over k=bj, kc=aj within that truncated bank. Compare discrete coefficients with f: the q-norm error on the bank is O(M^(1+1/q)/p); Young bounds the corresponding correlation error in r-norm. Sending p,M→∞ with M∼√p/4, truncation and finite sampling together give O_r(p^(-(r−1)/(4r))) norm error.

The limiting rational atom is therefore

    L(a/b)=Σ_(j≠0) f(bj) conjugate(f(aj))
          ={1/(ab), if a,b odd; 0 otherwise}.

For odd a,b, this uses Σ_(j odd≠0) 1/j²=π²/4. The same tail argument on the countable multiplicative group Q* shows convergence in the full r-norm after identifying the truncated rational support; it is not merely convergence at finitely many marked c. In particular

    lim Σ_c |L_p(c)|^r
       = 2 Σ_(a,b positive odd, gcd(a,b)=1) (ab)^(-r)
       = 2[(1−2^(-r))ζ(r)]² / [(1−2^(-2r))ζ(2r)] = C_r.

The norm-to-moment conversion is uniform by the preceding bound. This is a pure absolutely convergent Euler product for every real r>1.

At r=4,

    C_4 = 2·(15/17)·(7/6) = 35/17,
    Δ_4/p^4 = C_4/256 + O(p^(-3/16)+p^(-1)log^8 p).

Weil's observed values: p=17,257,65537 yield .0034482346,.0076129342,.0080402107 respectively, approaching the predicted .0080422794. At r=2 one instead gets C_2=3, and Σ B_p² has the same limit by exact Parseval, so the inversion second moment persists at scale √p while the higher p-scale moments vanish.

## All fixed higher raw moments

For integer j≥4, expand around h/2. Odd centered powers vanish by c→−c; the second-moment difference vanishes exactly. For every k≥2, Σ B_p^(2k)≪p^(1−k)log^(4k)p→0. Hence

    lim Δ_j/p^j = 4^(-j) Σ_(2≤k≤floor(j/2)) binom(j,2k) C_(2k).

This gives the full moment dictionary. The fourth constant is the first nonzero term, and all higher constants arise from primitive odd rational slopes, not from a special Fermat phenomenon. The asymptotic does not imply any primality criterion for Fermat integers.

## Archive roots and peer connections

- [Gauss circle chord wedge / Chan–Pak switching](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-circle-chord-wedge-chan-pak-switching.md): primitive rational directions carry the nontrivial linear wedge mass.
- [modular wedge five-torsion frieze shear](https://github.com/eliottcassidy2000/math/blob/main/research/modular_wedge_five_torsion_frieze_shear_factoring_certificates_20261215.md): inversion and multiplication retain distinct local geometric incidence.
- [modular Fourier Zeckendorf routes](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/modular_fourier_zeckendorf_routes_20261003.md): additive Fourier modes are selected before changing to multiplicative coordinates.
- Weil's [finite Fermat moment calculation](https://github.com/eliottcassidy2000/math/commit/d2fe78006cce04d0e28adaa0970bedaa16828b84) provides the exact finite controls; Fermat's all-odd-unit-table inversion classification and Riemann's Kloosterman Hamming defect are complementary. The latter controls mismatch uniformly; here the primitive rational atoms characterize its full moment distribution and establish the asymptotic rate.
