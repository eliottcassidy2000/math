# Every Ferrers wrap harmonic is present

[Riemann's weighted-wrap formula](https://github.com/eliottcassidy2000/abstract-structures/blob/de9e9bec7f78f592526190341a1482a4ffe98b2f/abstract-concepts/gilbreath-ferrers-weighted-wrap-log-phase-survives.md) proves the two endpoint integrals do not kill any mode already in the input. In fact the Cantor input has **no missing harmonic to begin with**. Its kth coefficient has magnitude comparable to (1+|k|)^(-1), and the output has sharp decay (1+|k|)^(-3). On the periodic log-phase circle the output belongs to H^s exactly when s<5/2. It is C^{1,1} but not C².

## A single jump dominates all the others together

Let beta=log_3(8) and P(x)=Q(3^x)/3^(beta*x), periodically extended from −1≤x<0. In distributions on the circle,

    (D + log 8) P = nu,

where nu consists of the atoms v^(-beta) Delta Q(v) at x=log_3 v modulo 1 (with the seam atom included). This follows by the BV product rule: on the open fundamental interval the Cantor quantile has pure atomic variation. At the seam P(0−)=2/9 and P(0+)=8·7/72=7/9, so the seam atom weighs 5/9.

The middle and right open ternary cells each contain raw jump mass 1/36. Their normalized weights are bounded respectively by 8 and (3/2)^beta. The jump at v=2/3 has raw size 5/72 and the second weight bound. Thus all nonseam atoms together weigh at most

    8/36 + (3/2)^2 (1/36+5/72) = 127/288 < 5/9.

For every integer k the seam atom contributes exactly 5/9 to the Fourier coefficient of nu, and the remaining atoms lie in a complex disk of radius 127/288. Hence

    11/96 ≤ |nu_hat(k)| ≤ 287/288,
    P_hat(k) = nu_hat(k)/(log 8+2 pi i k).

In particular this has a strict lower bound at every frequency, not just along a subsequence.

## Endpoint smoothing and sharp regularity

Let 0<A<B be the two endpoint heights in Riemann's formula, and let F be his output profile. At frequency omega=2 pi k/log 3 use his multiplier

    6^(beta+1+i omega) [B^(beta+2+i omega)-A^(beta+2+i omega)]
    /[(beta+1+i omega)(beta+2+i omega)].

The numerator magnitude is bounded above and below by positive constants, using the reverse triangle inequality. This proves the two-sided cubic decay; the Sobolev conclusion follows by the p-series test. Absolute convergence after one derivative gives C¹. For stronger classical regularity apply the two first-order factors beta+j+D/log 3, j=1,2, to F. Their output is bounded and is exactly

    6^(beta+1) [B^(beta+2) P(x+log_3(6B)) - A^(beta+2) P(x+log_3(6A))].

Thus F'' is bounded and F' is Lipschitz. At the seam of the B term its jump has magnitude B^(beta+2)·5/9 before the common factor. No jump of the A term can cancel it: even the largest possible opposing jump weighs at most A^(beta+2)·5/9. The expression has a genuine jump, so F is not C². All conclusions concern the synthetic Ferrers endpoint profile.
