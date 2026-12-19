# One pair of binary tails scales an entire Chan–Pak profile by seven

Use the [one-apex join reader](https://github.com/eliottcassidy2000/math/blob/1d76e28af96610f7ce5a7f4a13278c54cf462445/research/chan-pak-exact-target-inversion-by-reversed-suffix.md),
```
H(u,v) = (u+1)(v+1)+g(u)g(v)−e(u)e(v),   e(v)=[v even].
```
For u=2^k t−1 (t odd, k≥1), the recurrence for odd arguments strips all k trailing ones, so g(u)=g(t−1). At u'=m(u+1)−1 for odd m, the corresponding read is g(mt−1). The two profiles satisfy H(u',v)=m H(u,v) simultaneously at **every** v precisely if g(mt−1)=m g(t−1). The linear part already scales and the parity correction vanishes.

For m=7 take t=11: g(10)=9 and g(76)=63 by the recurrence, so the whole profile scales. The two addresses are u=11·2^k−1 and u'=77·2^k−1. Set k=1 and restrict the companion to v=2^l−1 (l≥1). Its g read is 1, and
```
H(21,v)=22·2^l+9,          H(153,v)=7 H(21,v).
```
At v=1, the first count is 53, and at v=0 it is 31, but for v=3 it is 97; the scaled counts are simultaneously 371,217,679. These pairs certify the sevenfold lane at these primes without a separate inverse search. The proof of scaling works no matter whether a target from the family is prime.

More generally, if g(mt−1)−m g(t−1)=δ, then the exact defect for the pair of profiles is δ g(v). A separate count-7 component would be invalid; this is a comparison between two genuine one-apex joins. It does not prove the prime frontier, since the displayed subfamily very clearly omits many p.
