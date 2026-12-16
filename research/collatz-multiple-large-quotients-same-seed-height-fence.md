# Two large table quotients cannot occur arbitrarily late on the same Collatz seed

Use the full-step chart of the [sharp broken-gap quotient bound](https://github.com/eliottcassidy2000/math/blob/f5cd3c25fed64fc4dc56bdafb6e65f13b07d4c9b/research/collatz-endpoint-quotient-sharp-broken-gap-budget.md). At a fixed positive seed let m_i=4x_i+s on either sign rail and let d_i=gcd(m_0,m_i). No trajectory or convergence conjecture is assumed.

For 0<=i<j write the affine update on the intervening word as
```
2^e m_j = 3^o m_i + s B_ij
```
with e halvings and o odd moves. Since the table sizes are odd, gcd(m_i,m_j)=gcd(m_i,B_ij). In particular gcd(d_i,d_j) divides B_ij. Both d_i and d_j divide the **same** m_0, so their least common multiple does too and
```
d_i d_j <= m_0 gcd(d_i,d_j) <= m_0 B_ij.
```
This is the useful common-frame distinction: sharing carry on a short suffix and spending distinct prime factors of the original table are not independent costs.

The unmarked uniform bound is B_ij <= (11/4) 2^(j-i). To see it directly, set t=j−i and write the number of halvings after the r-th odd letter from the right as lambda_r. Legal full words have lambda_r>=r−1. The normalized carry identity in the cited result gives, for o>=1,
```
B_ij / 2^t <= 8(3/4)^o − 7·2^(-o) − 3^o/2^t.
```
The maximum of the first two terms over positive integer o is 11/4 at o=2 (successive differences have the sign of 7/2−2·(3/2)^o). All-even words have B=2^t−1. If the intervening word has b>=1 broken gaps, the sharper bound from that paper applies to B_ij directly.

Now if d_i >= 2^(i-r_i) and d_j >= 2^(j-r_j), then the fixed initial mark has to satisfy
```
m_0 >= (4/11) · 2^(2i-r_i-r_j).
```
For a fixed allowed deficit r, there can therefore be **at most one** near-maximal quotient d_t>=2^(t-r) after t>(log_2(11m_0/4)+2r)/2. The bound is on the earlier horizon and does not grow if the second horizon is moved arbitrarily far away. If the intervening word has b broken gaps, using B_ij <= (17/2)·2^(j-i-b) gives the stronger height requirement m_0 >= (2/17)·2^(2i+b-r_i-r_j), with the exact broken-gap formula sharpening the constant and boundary. This rules out a proposed strategy of repeatedly demanding wide quotients from the same start at large horizons; it does not say large quotients are necessary for escape or exclude escape.

## Exact many-horizon compatibility in a named word

There is also a complete finite inverse statement. Fix a legal full prefix word through the largest requested horizon, let B_i=B_0i, and prescribe odd positive d_i at selected horizons. Set L=lcm_i d_i. There is a positive integer seed realizing all exact quotients if and only if
```
gcd(L,B_i)=d_i for every named i.
```
Necessity follows since L divides m_0 and d_i divides both L and B_i. For sufficiency put K=lcm_i (odd part of B_i), and choose m_0≡L mod K. Then gcd(m_0,B_i)=gcd(L,B_i) because m_0 is odd. This is one odd-modulus condition on n_0 via m_0=4n_0+s, independent of the nonempty dyadic parity cylinder for the named word. The Chinese remainder theorem provides infinitely many positive seeds on either sign. The exact strength of the common-prime restriction is thus explicit; no independence approximation is needed across horizons.

In a two-horizon example, the extremal one-odd word at length two (E O) has carry 7, while E O E O at length four has carry 35: with B=7 after E O, the next E makes B=9 and the last O makes B=3·9+2·4=35. Requesting quotient 1 first and 35 later is impossible although each request separately is legal. Requesting 7 and 35 is compatible by the criterion.
