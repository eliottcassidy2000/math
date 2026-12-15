# The logarithmic wait between parity mates is symmetric

Fix a rationally soluble orientation twist in the [mod-40 family](https://github.com/eliottcassidy2000/math/blob/8eeaae71cee5b47ecb2c1dbf6cd0d39685ba22dc/research/berggren-orientation-local-twist-classification-mod40.md). For a genuine Berggren parent m/n>1 of opposite parity, the [hypotenuse-preserving parity mate](https://github.com/eliottcassidy2000/math/blob/cb2a2a4913e830cfc309218079e061e7caaea404/research/fermat-berggren-parity-exact-hypotenuse-pairs-20261215.md) has reduced numerator m+n. It enters a numerator cutoff later by a logarithmic wait
```
w(t)=log(1+1/t),   t=m/n.
```
Among these parents ordered by numerator cutoff, the limiting distribution of w is symmetric about (log 2)/2. In particular its mean is exactly (log 2)/2 and its median is the same. This holds for every fixed soluble twist. Equivalently the limiting geometric mean of the ratio of mate numerator to parent numerator is √2.

To see this, let A(t)=(t+1)/(t−1) be the projective involution exchanging parity types, and use the [universal fixed-twist angular law](https://github.com/eliottcassidy2000/math/blob/30fb265ed027a7772697d3d82b7faf018d1edceb/research/berggren-fixed-twist-universal-angle-and-exact-parity-density.md). The limiting normalized measure ν on t>1 has density proportional to dt/√Q(t,1). It is invariant under A, by the homogeneous identity Q(m+n,m−n)=4Q(m,n) and the derivative −2/(t−1)². Meanwhile w(A(t))=log 2−w(t). The symmetry is a statement about the **distribution on genuine parents**; it does not make the odd–odd mate a second genuine representative. The pushforward is continuous and positive on (0,log 2), so the median is unique. The same symmetry holds in any positive-measure real selection invariant under A, for example a fixed interval constraint on the [normalized real volume](https://github.com/eliottcassidy2000/math/blob/7f102f8d30b70aa7dcc08890ca2699e2300c6a9a/research/berggren-fixed-twist-normalized-real-volume-law.md).

## Exact leading mass of the cutoff discrepancy

Write G(B), J(B) for the counts of opposite-parity and odd–odd lifts in t>1 with reduced numerator at most B. The known identity says that Δ(B)=G(B)−J(B) counts precisely the intervals [log m,log(m+n)) that contain log B. The **integrated** imbalance satisfies
```
integral_0^T Δ(exp(x)) dx ~ (log 2)/2 × G(exp(T)).
```
Indeed a pair whose interval entirely precedes T contributes exactly w(t). The boundary error is at most log 2 times G(exp(T))−G(exp(T)/2), which is o(G(exp(T))) by its asymptotic const·T^(r/2). The weighted empirical angular limit gives the announced mean. In particular this is an exact averaged coefficient in all ranks, rather than only a bound on the number of exceptional cutoffs for rank one.

More generally, count an unmatched pair only after it has been waiting at least y logarithmic units. If Δ_y is the resulting discrepancy, then for 0≤y<log 2,
```
integral_0^T Δ_y(exp(x)) dx / G(exp(T)) → integral (w(t)−y)_+ dν(t).
```
For y≥log 2 both sides vanish. This gives the full integrated waiting profile, with overlaps counted separately for each pair. It still does not imply a pointwise distribution for Δ, a gap law between starting cutoffs, or a recurrence along the integral Fermat spine.
