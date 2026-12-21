# Sharp moment degree for a three-shadow Gilbreath parity target

[Neményi's sharp full-board moment degree](https://github.com/eliottcassidy2000/math/blob/f83653658791fa42f323dcf0e66057592c134efc/research/nemenyi-gilbreath-three-shadows-cubic-dead-prime-trade.md) is k+l−3. [Shannon's exact target rank](https://github.com/eliottcassidy2000/math/blob/e1b5d24a26db9e42bbb85230e5f5f00388f518c1/research/shannon-gilbreath-three-shadow-target-rank-all-depths.md) instead minimizes the number of arbitrary linear bits. Here the resource is **largest degree of the supplied binomial moments**, and only one parity row is required. At depth three the full-board degree is still necessary except at two exact binary boundaries.

Let L=k+l−1 and N=L−4, with k,l≥3. At depth 3 the least moment degree, beyond the three shadows, is:
- L−3 if L is a power of two;
- L−4 if L−1 is a power of two and L≥9;
- L−2 otherwise.
At L=5 the target is already determined by the shadows and no extra moments are needed.

## All-depth criterion

An invisible integer trade is P=(x−1)(y−1)(x−y)Q. Put X=x−1, Y=y−1. If moments through total degree D vanish, then the coefficients of Q(X+1,Y+1) in degrees through D−3 vanish, by homogeneity and injectivity of multiplication by XY(X−Y). This argument also holds modulo two. Its marked tape modulo two is z(1+z)^2 Q(z,z). For each local degree j from 0 to N−1, a feasible monomial in X,Y projects diagonally to (1+z)^j, and there are no other projected local directions.

For a length-L tape polynomial A, the depth-d forward XOR row is exactly the coefficients of (1+z)^d A in degrees d through L−1, renumbered from zero. So the projected j-layer contributes exactly when **j+2+d has a binary submask in [max(0,d−1),L−2]**. To determine the least sufficient degree, take the largest contributing j and add 3. If none contribute, the shadows alone suffice. Sufficiency follows by killing all contributing layers, even if lower layers vanish independently. Necessity uses a single integral monomial X^uY^v of total degree j, which leaves all moments below j+3 unchanged and has nonzero target effect. This is sharp for unrestricted integer boards and their nonnegative positive/negative parts; valid prime charts are a strictly smaller domain.

## Why depth three has only two exceptions

At depth three the top local layer j=N−1 has exponent L. A submask in [2,L−2] exists except when L is a power of two or a power of two plus one: if there is a set bit of place value at least two below the highest bit, that place value itself lies in the interval. Otherwise the only submasks are the two extremes and possibly the two one-away extremes. If L is a power of two, the next layer has exponent L−1, and it contributes. If L−1 is a power of two, that next layer also vanishes, but the layer after it has exponent L−2, which itself is a visible submask. For L=5 both tests exhaust the available local range. In particular the missing moment degree is not inferred from the rank loss, although both come from the same cropped Pascal map.

For example, a 5-by-5 board (L=9) needs moment degree five to recover its depth-three parity row but degree seven to recover its whole zero-shadow trade. At L=10 the full degree eight is needed again. Nothing in this argument turns a parity tape into a literal prime row unless that row is already known to be binary.
