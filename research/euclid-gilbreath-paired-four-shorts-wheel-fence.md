# The first missing prime removes one row from the paired four-short fence

Let w≥4 be a power of two such that q=w+1 is prime, and set D=2w. Take four equal short even gaps A among longer even gaps B, starting with A, and require every prefix apex from D through D+R to be positive. Suppose q is the least prime not dividing B. The exact maximum R in the all-prime wheel model, allowing B to vary with that least missing prime, is
```
R = D−3.
```
The [run-cap model](https://github.com/eliottcassidy2000/abstract-structures/blob/6d7e218cd310d86748382b388ca352ea368261c1/abstract-concepts/gilbreath-many-short-dyadic-persistence-pairing-and-run-cap.md) instead reaches D−2. The difference is the residue of the initial prime offset, not a longer run.

**Forced shape near the end.** Modulo q no run of B can have length ≥w, so successive marks have distance ≤w. If R≥D−3, there must be one pair j,D+j and one interior unpaired mark s between R and D. (No pairs would force R≤w−2, and three noninitial marks cannot form two pairs.) The distances from j to s to D+j total D=2w, so both distances are w. Thus s=j+w and the run lengths following the four shorts are
```
j−1, w−1, w−1, R−j .
```
At R=D−2, the constraints s>R, s<D, and R−j≤w−1 force j=w−1. At R=D−1 no unpaired position is possible.

**Wheel obstruction at D−2.** Divide offsets by B mod q and write c=A/B. The two central long runs give residue arcs of w points each, starting at consecutive values separated by c+w−1. Two distinct arcs of w=q−1 points cover the whole wheel. Hence admissibility requires c=1−w. Their common start is 2c+j−1, so their one missing residue is 2c+j−2=j−2w mod q. At the forced index j=w−1 this is 0, which is itself the initial offset. Thus even the aligned wheel fills. This proves the stronger cap.

**Attain D−3.** Now choose j=w−2 and s=2w−2, giving run lengths (w−3,w−1,w−1,w−1). At c=1−w the last three arcs agree and miss −1 mod q. The first arc runs from 1−w through −2 and misses −1 as well, and the initial 0 is not −1. To pass other primes, take B divisible by every prime p≤4w−1 except q, with q∤B. (This bound equals the offset count; larger wheels are automatically incomplete.) At p|B the offsets lie in {0,A,2A,3A,4A}. Require A divisible by the primes p≤5 that divide B, and require A/B ≡1−w mod q. CRT gives such a positive A<B after multiplying B by a sufficiently large power of 2. The requirements are fixed-modulus and remain compatible. Every p then passes. The lost row is therefore exact in the wheel model, including w=4 (when q=5 and the condition on A is only modulo 6).

This does not show attainability at the cheapest primorial B, or among actual consecutive primes. It is an example of [marked wheel-versus-gap constraints](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md) where the run cap is not the actual local obstruction: the initial singleton fills the only hole.
