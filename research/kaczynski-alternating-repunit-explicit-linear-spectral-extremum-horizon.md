# Uniform spectral gaps and an explicit linear-in-lanes eventual fiber horizon

2026-12-22. Combines [the exact alternating/one-defect Fourier minimizers](https://github.com/eliottcassidy2000/math/commit/b9332dfa2d394964d4a51384f42174f0015ea5fb) with [the exact second shell](https://github.com/eliottcassidy2000/math/commit/519ee3bf1a149a7636427769921ec8450f1ae154). The new feature is a uniform explicit sufficient threshold, independent of enumerating b^r+1 frequencies.

For even b>=4, r>=1, N=b^r+1, let H(t)=product_(i=0)^(r−1)|cos(pi b^i t/N)| and rho=H(1). At a nonzero frequency the centered residues x_i of b^i t/N obey x_r=−x0; the integer carries k_i=b x_i−x_(i+1) determine the word. A single unit carry gives exactly ±b^i; every other nontrivial frequency has sum k_i²>=2. The antiperiodic shift is orthogonal, so sum x_i²>=2/(b+1)². Since −log cos(pi x)>=pi²x²/2, all other moduli eta<=exp(−pi²/(b+1)²).

For the dominant word x_i=b^i/N, sum x_i²<1/(b²−1) and |x_i|<1/b. The ratio −log cos(theta)/theta² is increasing on [0,pi/4] by its integral representation with integrand (1−u)sec²(u theta); its endpoint value is 8 log2/pi². Thus
```
log(rho/eta) >= pi²/(b+1)² − 8 log2/(b²−1)
             >= (3pi²/5−8log2)/(b²−1) > 1/[3(b²−1)].
```
This simple independent bound proves uniform separation, even without the exact second-shell formula.

## Uniform objective gap

Let G(z)=sum_i cos(2pi b^i z/N), with classified alternating or one-defect minimizers. Put t0=1/[2(b+1)], g(t)=1−cos(2pi t), g'=g'(t0)>=4pi/(b+1). The tangent and quadratic estimates in the exact minimizer theorem give gap gamma to the next score:
- Odd r: a carry magnitude >=3/2 pays at least g'/(b+1); an even number >=2 of same-sign adjacencies pays at least 2g'(b−2)/[b(b²−1)].
- Even r: subtract the one-defect upper excess g'/(b²−1)+2pi²/[(b+1)²(b²−1)] from the larger-carry and at-least-three-defect lower estimates. The smaller resulting bound is [g'(2−6/b)−2pi²/(b+1)²]/(b²−1).

Since b>=4, the latter is >=2pi(1−pi/(b+1))/[(b+1)(b²−1)] >2/(b+1)^3. The odd bound is larger. Thus gamma>2/(b+1)^3 uniformly in r.

At odd multiplicity m the dominant shifted contribution is −2rho^m G, and the remaining normalized Fourier modes have magnitude sum at most (N−1−2r)eta^m. All classified maximizers beat every other residue if (N−1)(eta/rho)^m<gamma. The estimates above prove the explicit sufficient condition
```
m > 3(b²−1)[r log b + 3 log(b+1) − log 2],    m odd.
```
Ties within the classified orbit are exact by its coordinate symmetry. This threshold is linear in the number of lanes at fixed radix, not sharp at the decimal m19 first-carry boundary.

## Three archive roots
- [Mersenne carry-variance sharp TV constant](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-mersenne-sharp-total-variation-constant-and-carry-variance.md): the named carry statistic controls deviation from uniform; here carry L² gives a uniform spectral gap directly.
- [Moore 27/125 spectral carries](https://github.com/eliottcassidy2000/math/blob/main/research/weil-moore-27-125-spectral-carries-and-pollock-fermat-fibres.md): preserve the actual cycle's shift action; the antiperiodic shift is an exact orthogonal operator.
- [Mixed-power Fourier clocks](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/mixed_power_fourier_clocks_and_dyadic_square_exception_20261210.md): primitive modes and residual bands matter separately. Here the residual shell is priced independently of r.

This is a finite-fiber extremum theorem, not a pi digit proof.
