# Exact optimal binary-feeder control at every width

At width n>=2 put d=n−1. A common fixed half-gap word over {1,2} exposes an affine coset of the order-d binary Pascal phase code on the binary feeder's T output slots, as in [the dyadic test](https://github.com/eliottcassidy2000/math/blob/0258bc2ccb53dc26ae849249f2752e87d4e06015/research/gauss-gilbreath-dyadic-fixed-word-pulse-covering-radius.md). Its maximum obtainable minimum pulse count R(d,T) is now exact at every width. Write P=least power of two >=d, T=qP+r (0<=r<P), and B=(P-r)floor(q/2)+r floor((q+1)/2). Then
```
R(0,T)=T.
If d=P, R(d,T)=B.
Otherwise put h=P/2. If q is even set s=max(0,r-h);
if q is odd set s=max(0,h-r). Then R(d,T)=B+R(d-h,s).
```
Each step removes the leading binary digit of d. For cap H, the full fixed-word integer synchronizer needs R(n−1,T)>=H−1, because a binary feeder can hold the pair H,H−2 apart until pulse H−1. For widths 6,7,8 and cap 4 the new lower bounds are 10,11,11 (previously 8,9,10). Width four and cap four still separate the models: binary needs seven, full integer control needs eight.

## Proof

The optimal guaranteed count over binary feeders is the maximum over target words of their minimum Hamming distance to the homogeneous Pascal code. Any coset is achievable: begin with physical gap 1, select a representative matching its first output by freely choosing an initial phase, then set later output bits by the unit coefficient of the newest boundary bit. Physical half-gaps 1 and 2 freely control each of the later new-only boundary bits. Either allowed first gap gives the same homogeneous code by [the free phase after the first append](https://github.com/eliottcassidy2000/math/blob/d42238e89109ff2b1edfe54ec48a8375d0f0ac18/research/gilbreath-fixed-two-gap-minimum-and-prime-alternation-barrier.md).

The P-th difference is a word XOR its shift by P. When d=P, any periodic phase is allowed, so optimal targets balance each lane. Otherwise write the P-bit phase in halves (v,w). Since h=P/2 is dyadic, its h-th difference is the word v XOR w repeated. Thus the only condition is v XOR w in the smaller order-(d−h) code.

For a paired lane with m and m' visits, let u,v be absolute imbalances of the target's bit counts in the two lanes. Choosing the locally preferred phase mismatches min(k,m−k) in each lane. Changing the chosen pair XOR from its preference costs min(u,v). Relative to the balanced base, however, the price of unbalancing is [(u−(m mod 2))+(v−(m' mod 2))]/2. This is at least min(u,v)−e, where e=1 if both visit counts are odd and e=0 otherwise. For mixed parities, the two imbalances differ in parity and their sum is at least 2min(u,v)+1; the same-parity cases follow directly. Thus increasing the imbalance can never improve the worst-case objective: its lost base pays for the full increase of the XOR mismatch cost. Balanced targets achieve base B and residual weights precisely on pairs for which both visit counts are odd. Their preferred XOR on these pairs is freely selectable. The pairs form a prefix of length max(0,r−h) for even q, a suffix of length max(0,h−r) for odd q. The periodic phase code is shift-invariant, so either reduces to a prefix of length s. This proves the recursion.

At T=P the value is the largest power of two <=P−d (zero when d=P). Direct enumeration of the initial bits and all target words agreed in all 81 (d,T) cases with T<=12 and d<=min(T,8). This concerns freely chosen control and binary feeders; it does not say a prime word is available or that nonbinary feeders attain the bound.

Archive lenses: finite-phase folding, field-versus-radix tags for distinguishing a lane from its multiplicity, and the hidden seam bit in XOR of two halves.
