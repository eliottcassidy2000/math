# The row-155 optimum has fundamental distance period 40

Let f(d) be the minimum number of fixed physical linear XOR reads separating each pair in the twenty row-155 words by at least d. The [uniform block of 76 reads](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md) attains distance 40. Here we prove that 40 is the fundamental eventual distance period and determine four classes exactly with no transient.

## Parity extension is an equality

For any positive even D, f(D)=f(D−1)+1. Append the XOR of all read masks: it adds a disagreement exactly to every pair at odd distance, turning distance at least D−1 into at least D. Conversely any one read can be deleted from a D-bank, losing at most one in every pair. The appended bit is itself an allowed physical linear read. These results concern the fixed bank model with repetitions allowed.

## Exact punctures

For every integer m≥1:
```
d       40m−3  40m−2  40m−1  40m
f(d)    76m−4  76m−3  76m−1  76m
```

Each physical read separates at most 100 of 190 pairs, giving f(d)≥ceil(19d/10). In the published block the three masks 11754,17454,27076 XOR to zero (in its 15-dimensional basis). Their pairwise contribution is even and at most two, so deleting the triple leaves 73 reads at distance at least 38. Also delete mask 847 to get 72 reads at distance at least 37. Deleting just one arbitrary read gives length 75 at distance at least 39. Appending m−1 uniform blocks and comparing with the distance-sum bound proves all four equalities.

## Minimality of the eventual period

Put E(d)=f(d)−19d/10. Along each class mod 40, E is nonincreasing (by appending the uniform block) and takes discrete values bounded below. Thus 40 is an eventual period. Any eventual period P is a multiple of 10 by integrality of f. At large multiples of 40, E vanishes. At d a multiple of 10 but not 40, E cannot vanish: tightness of the distance sum would force all pair distances exactly d and every cut balanced, contrary to the [marked four-space obstruction](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-row155-all-lies-uniform-cut-period.md), which forces 8|d. Therefore P is divisible by 40.

For t lies, G(t)=f(2t+1) has slope 19/5 and fundamental eventual affine period **20 lies / 76 reads**. Indeed a period of the excess on odd distances also preserves the excess on even distances shifted by one, by the parity equality. The distance period is then twice the period in t, so it must be divisible by 40. The formulas for t≡18,19 mod20 hold from their first occurrences. This leaves the remaining residue offsets open and does not generalize the finite row-155 certificate to the infinite prime input.
