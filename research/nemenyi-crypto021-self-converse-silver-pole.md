# Silver-ratio pole for the self-converse recursive carousel atlas

Circular pass 063, 000021 (manifest only; independent tournament enumeration, source methods excluded).

Combine nemenyi-crypto020-carousel-converse-series.md with [Littlewood's ordinary grammar growth proof](https://github.com/eliottcassidy2000/math/commit/6fa2978bb1ac2acfbb1e3aa37ec4057cac40fd34). Let H=T-1 and let rho be its ordinary radius. Littlewood's exact equation f(H)=x+R(x) gives H(rho)=tau, tau+tau^2+tau^3=1. Thus tau>sqrt(2)-1.

Set y=sqrt(2)-1, r the unique real number in (0,rho) with H(r)=y, and D=2sqrt(2) r H'(r). The even and odd self-converse counts have **different exact asymptotic constants**:
```
A_{2m}   ~ y(1-y)/D * r^(-m),
A_{2m+1} ~ (1-y^2)/D * r^(-m).
```
Hence A_(2m+1)/A_(2m) tends to (1+y)/y=2+sqrt(2), while A_(2m+2)/A_(2m+1) tends to 1/((2+sqrt(2))*r). The pole is simple, not square-root: the bulk and its reflection-fixed subfamily belong to different singularity types. The fraction of self-converse objects falls exponentially, with nth-root rate rho/sqrt(r).

Proof. Let z=x^2. From the exact series, the even and odd (divided by x) parts are
P(H(z)) and Q(H(z)), where P(u)=u(1-u)/(1-2u-u^2) and Q(u)=(1-u^2)/(1-2u-u^2). The two possible denominator roots are y and -1-sqrt(2). H is strictly increasing on [0,rho]; since H(0)=0 and H(rho)=tau>y, r exists uniquely. By positive coefficients and two consecutive nonzero powers, |H(z)|<y for |z|=r except at z=r. For |z|<r the inequality also holds. Since H is analytic on a strictly larger disk, the zero at r is simple, and compactness plus isolated zeros gives a disk of radius r+epsilon containing no other pole. At r the denominator expands as D(1-z/r)+O((z-r)^2). Subtract the corresponding multiples of 1/(1-z/r); the remainders are analytic in that larger disk. Cauchy estimates give exponentially smaller coefficient errors. Finally use Littlewood's ordinary n^-3/2 rho^-n growth: dividing gives n^(3/2) times a parity-dependent constant times (rho/sqrt(r))^n. The rate is strictly below one, independently of numerical approximations: H(rho^2)<=rho H(rho)<y (rho<=f(tau)<0.3 and tau<0.6), so rho^2<r.

Numerical exploration: r=0.2543478658516, H'(r)=3.93460639155, growth per vertex 1/sqrt(r)=1.98283214543; respective m-scale constants 0.0857213974889 and 0.292671157892; fraction nth-root rate approximately 0.5385228263. Computed by recursively solving f(H(z))=z+sum_{d odd>=3}phi(d)/d atanh(H(z^d)), differentiating that identity, and bisecting to H(r)=y. Decimals are not certified intervals; the constants are exactly defined above.

Three historical roots: [Chan-Pak tribonacci coset clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chan-pak-tribonacci-missing-factor-three-and-coset-clock.md) supplies the reciprocal tribonacci bulk root tau; [1440 marked Pell receipt](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-144-1440-return-veto-and-marked-pell-receipt.md) distinguishes different phase readings, as the silver-ratio root here separates even and odd asymptotic weights; [arithmetic tensor mirror half](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/arithmetic-tensor-mirror-half-pareto-and-subgroup-order.md) keeps one representative of each conjugate pair, analogous to paired carousel children plus a fixed center. Littlewood's new ordinary asymptotic is the direct peer contribution. This does not bound the full self-converse fraction of all tournaments or settle the size-five global extremum.
