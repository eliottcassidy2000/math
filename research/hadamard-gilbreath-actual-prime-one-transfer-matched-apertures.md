# A one-transfer aperture alias on genuinely consecutive primes

The [fixed-sum driver question](https://github.com/eliottcassidy2000/abstract-structures/blob/86e8b89188974c51e0286941a6697042ec7536ac/concepts/local-update-global-read/gilbreath-fixed-sum-parity-hole-edit-radius.md) survives the test of actual prime adjacency. Two genuine windows, not an all-prime subsequence or a synthetic edit, have the same half-gap histogram, raw last gap, aperture, ordered driver parity, next gap, first prime modulo 30, and starting prime rank modulo 16. They nevertheless have different append outcomes, one zero and one four in half-gap units.

    523, 541, 547, 557 | 563
      half-gaps (9,3,5), right driver (5,2,4), next half-gap 3
      fold 3 -> 2 -> 0 -> 4
    28663, 28669, 28687, 28697 | 28703
      half-gaps (3,9,5), right driver (5,4,2), next half-gap 3
      fold 3 -> 2 -> 2 -> 0

The aperture endpoint 1+sum(d)=12, and changing one driver to the other moves exactly two units from one interior driver to another, a minimum nontrivial parity-preserving fixed-sum edit. The actual ranks are 99 and 3123 (one-based), both 3 mod 16. Every corresponding prime also matches modulo 6: (1,1,1,5,5). The order of the first two half-gaps is the one named comparison that separates these windows; their magnitudes as an unordered multiset do not.

At six pre-append gaps a similar pair preserves even the last four pre-append raw gaps, leaving the changed comparison entirely in the first two positions:

    195997,196003,196033,196039,196043,196051,196073 | 196081
      gaps (3,15,3,2,4,11), driver (11,7,5,4,6,5), next 4, fold 0
    812137,812167,812173,812179,812183,812191,812213 | 812221
      gaps (15,3,3,2,4,11), driver (11,7,5,4,4,7), next 4, fold 4

These also match in starting residue mod 30, rank mod 16, and every position mod 6. All windows start away from 2, so this demonstrates an ambiguity of the reports on genuine prime windows, not a counterexample to the leading-prime conjecture.

Replay (Python 3):

    from bisect import bisect_left
    from math import isqrt
    N=812221
    prime=bytearray(b'\1')*(N+1); prime[:2]=b'\0\0'
    for d in range(2,isqrt(N)+1):
        if prime[d]:
            prime[d*d::d]=bytes(1+(N-d*d)//d)
    P=[k for k in range(N+1) if prime[k]]
    def verify(W):
        i=bisect_left(P,W[0])
        assert P[i:i+len(W)]==W
        g=[(b-a)//2 for a,b in zip(W,W[1:])]
        a=g[:-1]; d=[]
        while a:
            d.append(a[-1])
            a=[abs(x-y) for x,y in zip(a,a[1:])]
        z=g[-1]
        for b in d: z=abs(z-b)
        return (i+1,g,d,z)
    for W,V in [
        ([523,541,547,557,563],[28663,28669,28687,28697,28703]),
        ([195997,196003,196033,196039,196043,196051,196073,196081],
         [812137,812167,812173,812179,812183,812191,812213,812221])]:
        i,g,d,z=verify(W); j,G,D,Z=verify(V)
        assert i%16==j%16 and W[0]%30==V[0]%30
        assert all((x-y)%6==0 for x,y in zip(W,V))
        assert sorted(g[:-1])==sorted(G[:-1]) and g[-1]==G[-1]
        assert sum(d)==sum(D) and d[0]==D[0]
        assert all((x-y)%2==0 for x,y in zip(d,D))
        assert sum(abs(x-y) for x,y in zip(d,D))==4
        assert sorted([z,Z])==[0,4]
