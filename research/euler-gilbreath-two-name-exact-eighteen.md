# Exact optimum at 18 names

Let H=18²−(1+2p)18+2p+p². The [sharp uniform threshold proof](https://github.com/eliottcassidy2000/math/blob/17c2166804aef03d69b5be3f5b240f7160a8a999/research/hadamard-gilbreath-two-name-inverse-exact-threshold-nineteen.md) gives a better-than-H construction at 18 for small p. Its strict sublevel analysis also proves that at 18 this competitor is the only possible graph type that can beat H.

Indeed the exact off-cycle bridge bounds already exceed H at n=18. The positive nonincident cycle edge then forces a triangle, and no root tree would force n<=16. Hence a strictly better graph must have a single root child with t leaves, u and v leaves on the two other triangle vertices, and c<=1 vertices outside the root component. A single outside vertex cannot itself form an odd unicycle, so in fact c=0. Even if c=1 were allowed, its u,v<=2 bound would imply t>=9. In the actual c=0 case u,v<=3 and t=14−u−v>=8. If t>=9, the root bridge has cost at least H+28+14p−p², more than H. Therefore strict improvement forces t=8 and u=v=3, uniquely up to relabeling.

The competing graph's scaled cost minus H is max(-4,2p−2,−2+16p−p²); the constant -4 is never active for p in (0,1). The two-star graph supplies H for all p. The exact scaled optimum at n=18 is thus

    H + min(0, max(2p−2, −2+16p−p²)).

The quadratic term exceeds the linear term by 14p−p², strictly positive on (0,1). Thus the formula simplifies to

    (H + min(0, −2+16p−p²))/p²

for the unscaled norm. Below p=8−sqrt(62) the sole optimizing graph type is the one-root-child competitor. At and above the threshold the two-star family attains H; no uniqueness claim is made there.
