# All-even exact weighted Ferrers tariff: an elementary Fourier AM–GM proof

Dec 22, 2026. Completes the global sign-count comparison for **every even row count**, not only rows through 100 or the Gaussian asymptotic. Uses the independent Bernoulli/Beta mixture of [Gauss](https://github.com/eliottcassidy2000/math/commit/69fb5050cfe113afe07265a02b6226af7cf16d39) and the exact [Euclid median](https://github.com/eliottcassidy2000/math/commit/deaa365cd09fbfa61497a5ceb949acce4b6f229d). The odds are a separate remaining step; this is a local edit tariff, not unrestricted Erdős #151.

Let x_1,...,x_m be arbitrary real signed weights with sum |x_i|=1, where signs specify column entries (zero weights allowed). The exact expected minimum prefix edit rate under a uniform permutation is (1-F(x))/2, with
```
F(x) = sum_(nonempty S⊂[m]) |sum_(i∈S) x_i|/(|S| binom(m,|S|))
     = integral_0^1 E |sum_i x_i Bernoulli_i(p)| dp/p.
```
The latter equality follows by integrating the independent Bernoulli subset probability: integral p^(r-1)(1-p)^(m-r) dp = (r-1)!(m-r)!/m!. The signed drift term cancels via the finite exchangeable maximum identity from the prior note. No restriction to a two-level weight profile is needed for the argument.

## Pointwise absolute moment inequality

For p in (0,1), define f_p(u)=|1-p+p exp(iu)|. For arbitrary x as above, the characteristic function of Y=sum x_i Bernoulli_i(p) is prod_i(1-p+p exp(is x_i)). Consequently, using real part <= modulus and the arithmetic-geometric mean inequality for f_p(s x_i)^m,
```
1-Re E exp(isY)
 >= 1-prod_i f_p(s x_i)
 >= (1/m) sum_i [1-f_p(s x_i)^m].
```
All right-hand summands are nonnegative. The elementary absolute moment identity E|Y|=(2/pi) integral_0^∞ (1-Re E exp(isY))/s² ds follows by scaling the integral of (1-cos u)/u², which is pi/2. Integrate the inequality and substitute u=|x_i|s (a zero weight contributes zero). Because sum |x_i|=1, we obtain the universal pointwise lower bound
```
E|Y| >= (2/(m pi)) integral_0^∞ [1-f_p(u)^m]/u² du.
```
For even m=2n, take x to consist of n equal positive and n equal negative weights of magnitude 1/m. Its characteristic function is exactly f_p(s/m)^m, a real nonnegative number, and equality holds in both pointwise inequalities. Thus this balanced profile is a global minimum for every p simultaneously and therefore also for the beta-integrated F.

For 0<p<1 equality in the AM–GM integral forces all magnitudes equal: near s=0, f_p(s x_i)=1-p(1-p)x_i²s²/2+O(s⁴), and different magnitudes give strict inequality on a whole interval. Equality in the real-part inequality then forces equal counts of positive and negative weights, since the imaginary linear term of the characteristic function is p sum x_i. Hence the minimizing profile is unique up to permutation and global sign for **every even m**, including zero-weight competitors.

## Exact value and odd bound

From the established balanced simple-walk formula (or the Euclid median at equal masses), at m=2n the expected edit tariff is exactly
```
rho_(2n) = [(2n+1) binom(2n,n)-2^(2n)]/[4n binom(2n,n)].
```
This proves the finite balanced law on all even dimensions, not merely asymptotically, using an exact norm inequality rather than a numerical optimizer.

At odd m the same Fourier inequality still holds, but equality in both steps would require all magnitudes equal and the sign counts equal, which is impossible. Appending one weight zero to make m+1 even leaves F(x) unchanged in the independent Bernoulli formula, so the all-even result gives the universal upper bound rho_(2n+1)<rho_(2n+2). The [odd/even deletion construction](https://github.com/eliottcassidy2000/math/commit/6be7b43a2016ed3d7f735911a7c72f6ae0a11cf2) gives rho_(2n+1)>=rho_(2n). Neither of these arguments yet forces equality with the lower endpoint. Thus the only remaining exact sign count problem is the odd shore. No inference about the global #151 graph problem is made.

## Archive splices

- [June tournament Fourier/Gram dictionary](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/tournament-matrix-classic-results-atlas-codex-s210.md): isolate the actual matrix/character read before collapsing it to a scalar. The separate control of real phase and modulus is decisive here.
- [Marked circuit component gain and one-seam alphabet](https://github.com/eliottcassidy2000/math/blob/main/research/weil-marked-circuit-component-gain-and-one-seam-alphabet.md): equality of an averaged bound forces equality at every sufficiently supported piece; here strict AM–GM plus the local phase pins both magnitudes and counts.
- [Large collision moments, Fourier alias fractional guard](https://github.com/eliottcassidy2000/math/commit/acbe5db1b06eb57a6005a3c1eac59ca22d43c190): optimizing Fourier factors can require tracking each frequency; in the Ferrers integral the homogeneity of the absolute moment makes AM–GM exact rather than approximate.

All even row counts solved for the weighted local tariff. All odd row counts still open beyond the finite proof through 100.
