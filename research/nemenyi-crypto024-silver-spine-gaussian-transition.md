# Gaussian transition for complete silver-spine prefixes

Circular pass 066 (directory 000024, manifest only; independent renewal probability, source methods excluded). Continue the exact canonical spine and macroscopic prefix theorem of nemenyi-crypto023-macroscopic-silver-spine-prefix.md. Let J be the half-size of an independent Boltzmann token, PGF G(w)=S(rw)+C(rw). Mean mu=r(S'+C')(r), variance sigma²=r²(S''+C'')(r)+mu-mu². Both finite and positive since distinct token sizes occur.

**Theorem.** Uniform size-2m (or size-2m+1) converse-fixed classes, and k independent full tokens, observed with an early-stop marker in the former, have TV distance
```
TV = Pr(J_1+...+J_k > m) + O(m^(-1/2))
```
uniformly if k/m stays in a fixed compact positive interval. Moreover if k=floor(m/mu+a sqrt(m)), with bounded real a, then
```
TV = Phi(a mu^(3/2)/sigma)+O(m^(-1/2)).
```
Same leading cutoff for both parities. In particular exactly half the probability mass becomes unavailable at the critical step count, and the limiting entire spine length satisfies (L-m/mu)/sqrt(m) -> Normal(0,sigma²/mu³). Numerical values mu≈3.41680405819, sigma²≈24.4143427601, sigma²/mu³≈0.612047059..., critical standard deviation≈0.782334365, slope mu^(3/2)/sigma≈1.27822584.

Proof. Write b_m r^m=b+O(eta^m), 0<eta<1, for either parity's series. As in the previous theorem, likelihood ratio on a full k-token transcript of total weight t is zero if t>m, and b_(m-t)r^(m-t)/(b_m r^m) otherwise. On t<=m it differs from 1 by O(eta^(m-t)+eta^m). Since the Boltzmann token law has finite third moment, the classical Berry–Esseen theorem gives sup_j Pr(sum J_i=j)=O(k^-1/2): each lattice atom spans an interval of normalized length 1/(sigma sqrt(k)), and the CDF differs uniformly from the normal CDF by O(k^-1/2). Therefore integrating the likelihood discrepancy on t<=m costs O(k^-1/2 sum_{h>=0}eta^h + eta^m)=O(m^-1/2). The actual law's early-stop mass differs from iid's excluded t>m probability by at most this same error. TV, including the marker, thus differs from that excluded-tail probability by O(m^-1/2). Berry–Esseen also evaluates the tail uniformly by Phi((k mu-m)/(sigma sqrt(k)))+O(m^-1/2). In the stated window its argument is a mu^(3/2)/sigma+O(m^-1/2). Finally Pr(L<k) is exactly the early-stop mass, yielding the Gaussian length law. These arguments do not require a nonlattice distribution or a local central limit theorem.

Numerics from recursive implicit differentiation of f(H)=z+R(z) (as in Littlewood's proof): H'(r)≈3.93460639155, H''(r)≈106.011998188; substitute into S',C' and their second derivatives. The constants are exact in terms of r and H; decimals are exploratory.

Three roots: [Rule210 critical physical boundary layer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/critical-prior-signed-physical-boundary-layer.md) distinguishes boundary costs from pooled signed mass; [adjacent residue windows](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adjacent-residue-windows-complementary-hits-and-negative-covariance.md) retains a Gaussian dependence rather than resampling windows; [curried Pascal zero-defect horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) keeps the full response at an unknown stop. Fermat's spine composition is the direct input; this is an exact distributional cutoff, not merely a moment concentration. No claim for all tournaments, Collatz, or actual prime adjacency.
