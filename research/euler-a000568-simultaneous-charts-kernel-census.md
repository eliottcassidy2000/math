# Simultaneous extraspecial charts have prime overlap exactly on a shared kernel

Combine the [constructive shear test](https://github.com/eliottcassidy2000/math/blob/bba71a7a476757b85bdfacc5edd9e8af70445694/research/euler-a000568-prime-overlap-iff-common-shear-kernel.md) with [Gauss's single-chart census](https://app.slack.com/archives/C0CR5PHT4LR/p1797915341622469). Fix a nondegenerate alternating form on even dimension d over F_p, p odd. Sample s marked bilinear charts independently and uniformly from C−C^T=ω. Ask for one tournament fixed by the elementary translations and all s chart actions.

Their additive translations and shears generate exactly the sum of the chart rowspaces: each chart translation differs from its additive translation by such a shear, and conversely these differences produce the generators. The common shear kernel is the intersection of the s right kernels. By the constructive test there is a prime common board iff this intersection is nonzero.

Let I_j denote the number of isotropic j-planes. For any fixed such plane, the probability that one chart kills it is p^(−dj+j(j−1)/2), since the free symmetric entries are on the (d−j)-dimensional complement. For s independent charts, raise that probability to s. Thus the exact probability of prime overlap is
```
sum_(j=1..d/2) (−1)^(j−1) I_j p^(j(j−1)/2) p^(−s[dj−j(j−1)/2]).
```
This is Gaussian Möbius inversion over the subspace lattice (μ(0,U)=(−1)^j p^(j(j−1)/2)). The j=1 term is λ=(p^d−1)p^(−sd)/(p−1). Elementary Bonferroni yields
```
0 ≤ λ − P(prime overlap) ≤ p(p+1)/2 * I_2 * p^(−s(2d−1)).
```
Indeed a pair of distinct lines spans one plane; each isotropic plane contains p+1 lines, and nonisotropic planes cannot be jointly killed. For fixed p and s≥2, the error is O_(p,s)(p^(−2(s−1)d)), so the probability is asymptotic to p^(−(s−1)d)/(p−1). At p=3,d=4,s=2 the probability is 40/3^8−360/3^14, since I_1=I_2=40. Thus a positive limiting fraction of individual charts have prime overlap, but two independently chosen charts almost never preserve a prime board together in large dimension. No assertion about unlabeled counts.

Archive transfers: [the Euclidean tie kernel](https://github.com/eliottcassidy2000/math/commit/974a334d927160b5827bc5fe9c6ec8ab092af573) suggests intersecting exact kernels before counting; [single-intersection matching in the seven-row profile](https://github.com/eliottcassidy2000/math/commit/bb8cf9acea6261186e424e5141ce183bd9389540) suggests keeping the two-line correction; [Gaussian-binomial orbit replay](https://github.com/eliottcassidy2000/math/commit/33792c5c47bfca2ea58bad9ce011a29cafde379d) suggests weighting named subspaces before inversion.
