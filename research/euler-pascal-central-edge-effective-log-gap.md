# The genus-one carry edge has an effective logarithmic lower gap

In every odd base q=2h+1, a non-reflected shortest five-site antidiagonal tie satisfies

    Δ = 4h/3−s  ≥  c (log q)^(1/76800)

for all sufficiently large q, with absolute effectively computable c>0 and threshold. This is very weak quantitatively, but strengthens the [fixed-offset genus-one argument](https://github.com/eliottcassidy2000/math/blob/b20bfbb05aedf32d0e58ec57d9f09ba8089b68d5/research/pascal-central-edge-elliptic-slices-and-unbounded-gap.md) from finiteness to a uniform effective bound. It covers the irrational central branches without a restriction on the prime factors of q. It is not a power of q.

## Apply the height bound before fixing a slice

For central-2 words near the edge use T=6b−q, R=q−2d, H=3T−R. Write M=1+|Δ|. The [quantitative profiles](https://github.com/eliottcassidy2000/math/blob/47e6e7f2e108beb690a82454fc82820fb9e6c096/research/euler-pascal-five-site-capacity-rigidity-profiles.md) give |R|+|T|≪M. The proof of [subroot quantization](https://github.com/eliottcassidy2000/math/blob/86ddebf6a5e385af86fd842c717fdae30ae457e8/research/pascal-five-site-subroot-central-profile-quantization.md) applies uniformly eventually when M≤q^(1/3): otherwise a sequence of exceptions would be a sub-square-root sequence and would contradict its bounded discrete H conclusion. For clarity on effectiveness, the relation 6P=Hq−4RT and the normalized trace equation give H within O(M²/q) of the function H(u)=(12−8u)/(u(4/3−u)) on [1/3,1], with an additional O(M/q) error from enlarging that interval by O(M/q). Thus 12≤H≤28 because H is even; H=12 is then excluded by the same exact equation RT·ae=3q from that proof. All inequalities in this step are elementary with effective constants.

The slice is y²=F_(H,T)(q), an integral quartic. Its squarefreeness for every allowed H,T is the exact resultant check in the linked genus-one note. Let L(F)=max(1,absolute values of all coefficients). We have

    L(F_(H,T)) ≪ (1+|T|)^6 ≪ M^6.

Indeed the coefficients of B=X+T, D=3(X−R), and S=B+D−12 are O(1+|T|), those of Q=HX−4RT are O((1+|T|)^2), and the squared bracket in F has coefficient degree at most 6 in T. The other term has degree at most 4 in T.

Now apply [Bérczes–Evertse–Győry, Theorem 2.2, equation (2.6)](https://publi.math.unideb.hu/paper/1797/download/10_5486_PMD_2013_5748.pdf#page=4). For an integral squarefree polynomial of degree n=4, K=Q, S={∞}, and multiplier 1, it gives

    log max(1,|q|) ≤ 16^(212·4^4) L(F)^(50·4^4).

In particular log q ≪ M^(6·50·4^4)=M^76800. The earlier capacity bound gives Δ≥−O(1), so for sufficiently large q this implies the displayed lower bound for Δ itself.

If M>q^(1/3) the logarithmic bound is immediate from the same capacity bound. Endpoint words already satisfy the [cubic-root gap](https://github.com/eliottcassidy2000/math/blob/47f9066a7c1a7313f27d7f3539f96d2443915f9b/research/pascal-five-site-endpoint-cubic-edge-gap.md); the three-profile proof excludes other bounded central digits near the edge. This argument concerns the formal carry model, not consecutive primes or Gilbreath’s left wall.
