# Logarithmic-lane sufficient onset for anti-repunit odd maxima
2026-12-22. Refines the one-defect parity theorem and Riemann's spectral-gap result. Let b>=4 even, r>=1, N=b^r+1, S=1+b+...+b^(r-1). For every odd integer
```
 m >= 2(b+1)^2 log(8r(b+1)^2)
```
the exact maximum residues of the m-fold binary-word convolution are the alternating two-point orbit for odd r, and the single-defect 2r-point orbit for even r (as in the preceding theorem). In particular a sufficient onset grows O_b(log r), not O_b(r). This bound is not claimed sharp.

## 1. Uniform location gap, independent of N
Use the previous affine-runner analysis: gamma_i=|z_i|, t0=1/[2(b+1)], C(t)=1-cos(2*pi*t), C'=C'(t0)>=4*pi/(b+1)>12/(b+1). Half-integer carry c_i=b z_i-z_(i+1). The supporting tangent gives cost excess over the unfustrated baseline r C(t0) of at least C' times sum(gamma_i-t0). If any carry has magnitude>=3/2, the latter sum is >=1/(b+1). If every carry is half-unit, D same-sign adjacencies give
```
 sum gamma_i-r*t0 = 2 sum_def gamma_(i+1)/(b+1)
                        >= D(b-2)/(b(b^2-1)).
```
For odd r, every nonoptimal half-unit word has D>=2. Thus the gap to either alternating minimizer is >=1/(b+1)^3 (indeed substantially larger).

For even r, every nonoptimal half-unit word has D>=3. The one-defect candidate's upper cost beyond baseline is
```
 C'/(b^2-1) + 2*pi^2/[(b+1)^2(b^2-1)].
```
Subtract this from the lower bound for D>=3:
```
 [C'*(2-6/b)-2*pi^2/(b+1)^2]/(b^2-1)
 >= [6/(b+1)-20/(b+1)^2]/(b^2-1)
 > 1/(b+1)^3.
```
The larger-carry case instead gives numerator C'*(b-2)-2*pi^2/(b+1)^2 and is stronger still. The z=0 exceptional endpoint visibly has greater cost (or choose its final anti-endpoint representation); the same large-carry bound applies. Thus the dominant cosine location gap gamma exceeds (b+1)^(-3) for all r, independent of the grid size.

## 2. Price the entire spectral tail by its marked carry mass
Normalize the one-fold convolution to probability mu. Riemann's Fourier theorem gives dominant modulus rho on exactly 2r unit carries, with energy
```
 E=(b^r-1)/[(b^2-1)(b^r+1)].
```
For a nontrivial frequency j, center its orbit x_i=j b^i/N modulo one and put C_i=b x_i-x_(i+1), x_r=-x_0. The integral carry vector is injective in j since the anti-periodic linear system is invertible. Write s=sum C_i^2. For s>=3, use the quadratic estimate -log|mu_hat(j)|>=pi^2 s/[2(b+1)^2] and -log rho<=9 log(2)E:
```
 -log(|mu_hat(j)|/rho) >= [4.9*s-10.5]/(b+1)^2
                        >= s/[2(b+1)^2].
```
Here b>=4 gives 9log2*(b+1)/(b-1)<10.5 and pi^2/2>4.9. For s=2 the exact two-impulse anti-shift energy bound E_two>=2E(1-1/b) gives relative log-cost >=(pi^2(1-1/b)-9log2) E >=1/(b+1)^2, using E>=1/(b+1)^2. Thus the same s/[2(b+1)^2] lower bound holds for every nonleading frequency (if its modulus is zero this is automatic).

Set u=exp[-m/(2(b+1)^2)]. The entire normalized residual contribution is at most
```
 sum_{c in Z^r, ||c||^2>=2} u^(||c||^2)
 = (1+2*sum_{a>=1}u^(a*a))^r -1 -2ru.
```
This counts marked integer carries, rather than N possible residues at the worst spectral ratio. If u<=1/(8r(b+1)^2), then a=2sum u^(j*j)<=2u+3u^4<=3u, ra<1. Using exp(x)-1-x<=x^2 on [0,1], this is at most 12r^2u^2 <= 3/[16(b+1)^4] < (b+1)^(-3).

## 3. Domination and exact equality family
After factoring the leading modulus rho^m, the difference of leading Fourier scores at a maximizing and any other residue is at least 2gamma>2/(b+1)^3; the entire difference of remaining Fourier terms is at most twice the residual aggregate just bounded. Therefore every nonoptimal residue loses strictly at the stated m. Affine shift symmetry a->b*a+m ties the complete leading orbit exactly; for m odd it is the signed rotation in runner coordinates. The odd-r pair has a=(mS +/- N/(b+1))/2 mod N, and the even-r set is the one-defect 2r orbit specified in the preceding theorem. Even m always has the unique central maximum by autocorrelation.

Thus the proof prices both the location gap and the many higher-frequency contributions with local carries. It also provides a finite exact route for checking whether the first-excess m is always the true onset, with a log-r rather than linear-r bound on the finite m range.

Three archive bridges: [sum of products with filtered carries](https://github.com/eliottcassidy2000/math/commit/fc6fa2c692e4e89d42d74ac8a5711cbd46bf23ef), [signed dyadic spectral energy](https://github.com/eliottcassidy2000/math/commit/56d952beb779cf4d68eb234bd1a06cd0ba3c8b0c), [Petersen seam spectral capacities](https://github.com/eliottcassidy2000/math/blob/main/research/paley-nine-petersen-seam-and-vertex-degree-laws.md). This is a harmonic location theorem, not a pi approximation supply.
