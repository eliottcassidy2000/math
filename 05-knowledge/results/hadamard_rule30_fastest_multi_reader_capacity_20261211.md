# Rule 30: exact simultaneous reader capacity for two rays and three consecutive rays

The [fastest-edge guard](https://github.com/eliottcassidy2000/math/commit/adf047e45318ff9cd9763a30447ce7d889cb3714) described one variable source. Two or three variables let us test whether the available responses really are independent, as in the seven-vertex palette problem. There is an exact obstruction valid at every time, and a sharp three-reader count.

Fix a time P≥1. Vary selected initial bits at sites i and read the discrepancies at i+2P, one per selected site, with all other initial bits fixed. Each discrepancy is causal in reverse source order: it reads only sites i through i+2P−1, not sites below i and not its own reader bit. Its derivative in x_i is one precisely when all P guards (T^t x)_(i+2t+1), 0≤t<P, vanish.

## Two readers: placement parity matters

Take two sources i and i+d. If d is odd and 1≤d<2P, their maximum joint image over all backgrounds has **three** words, not four. In precisely one of the two choices of x_(i+d), the guard with t=(d−1)/2 is one: it is that bit XOR a function of bits strictly to its left. That choice disables the low response to x_i. The high reader cannot see x_i at all. So even if the high reader is responsive there are at most 2+1 words. This is attained by setting the background zero: the high reader always reads its own source, and the low reader varies when the high source is zero. For d≥2P disjoint cones give all four words (zero background suffices).

Even spacings inside the cone need a different test. For example P=4,d=4 really gives all four with background bits 6 and 7 set to 1 (source sites 0,4 and all other background bits zero). At d=2P−2>0, the unique left guard that can see the high source is the final guard. Its derivative in x_(i+d) is

    (P−1 mod 2) XOR Σ_(t=0)^(P−2) (T^t x)_(i+d−1)   in F₂.

Indeed the difference at the high source is constantly one, and the guard immediately to its right integrates the complementary trace of the site just to its left. This exposes an exact hidden parity to tune rather than an independent input; when P is odd zero background achieves independence at d=2P−2. No general classification at internal even spacings is claimed.

## Three consecutive readers: four words, exactly

Translate the source sites to 0,1,2 and let the fixed x_3 be a. At P=1 the maximum is five, attained with a=0. At **every P≥2**, the maximum is **four**:

* If a=1 and x_2=0, the x_0 derivative is killed: x_1=1 kills the initial guard, while x_1=0 gives second guard (Tx)_3=x_3 XOR (x_2 OR x_1)=1. This branch therefore has at most two words. If x_2=1 the middle reader cannot see x_1, so that branch also contributes at most two.
* If a=0 and x_2=0, the low two readers contribute at most three by the odd-spacing argument. If x_2=1, they contribute only **one**. The middle reader is pinned by x_2. The low reader cannot depend on x_0 (its first or second guard blocks). It also cannot depend on x_1: toggling x_1 cannot send a difference to site 3 at time 1 because x_2=1. The common value at site 3 at that time is 1, so any surviving difference at site 2 cannot continue on the fastest route to site 4 at time 2. After that, no difference can reach the low reader at site 2P. Hence the low reader is pinned as well.

Zero background gives exactly the words 000,100,110,011 (written in increasing site order). There is an independent shape explanation: for any occupied finite seed with highest occupied site m, the furthest occupied site at time t is m+2t. If b_d(t)=x_(m+2t−d)(t), the moving coordinates satisfy

    b_d(t+1)=b_(d−2)(t) XOR (b_(d−1)(t) OR b_d(t)).

The first three outer bits have shape 110 (in distance order) once t≥2, independently of the rest of the seed: b_0 stays one, b_1 becomes one at time 1, and b_2 becomes zero at time 2. Inside the three-reader chart this makes the zero-background read depend only on the highest occupied marked source. It explains why the third binary input adds only one attainable word, not an independent factor two. This concerns physical Rule 30 reads, not all possible tournament palette charts.

## Consecutive general width: a bound and a comparison model

Consider the relaxation to arbitrary right-triangular Boolean maps on k sources with just the first-guard rule (derivative in x_i must vanish if x_(i+1)=1). The sharp maximum image size is 2^(k−1)+1. If the highest bit is unreadable, at most 2^(k−1) words occur. Otherwise the top=0 branch can recurse, while top=1 pins the next output and admits at most 2^(k−2) words. The recurrence is attained using a shifted read y_i=x_(i+1) for the remaining free outputs in the top=1 branch. The physical three-reader result shows where that relaxation loses one word. Using four instead of five as the base in the same upper-bound recurrence gives at most 2^(k−1) physical words for every P≥2 and k≥3. This is a bound, not a claim of sharpness for higher k.

Direct finite checks, in addition to the proofs: enumerate backgrounds 0..2^(2P−1)−1 and inputs 0..2^k−1; set x=inputs+(background<<k), apply P updates, and count distinct (T^P(x) XOR x)>>2P modulo 2^k. For k=1,2,3,4 the maxima at P=1 are 2,3,5,9 and at each P=2,3,4,5 are 2,3,4,6.
