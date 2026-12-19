# Pythagorean lattice switches give sharp marked Pollock box bounds

The [Pythagorean hinge](../05-knowledge/results/pollock_hadwiger_pythagorean_hinge_20261129/README.md) keeps a tetrahedral sum fixed by keeping an offset norm fixed. The [FCC/BCC Pollock shell test](./pollock-octahedral-solid-parity-exact-paired-shells.md) uses parity to identify valid norms, but a shell still has to fit in the positive index box. And the [diagonal reflection](./gauss-pollock-octahedral-sharp-cubic-reflection-box.md) repairs two classes modulo 3 but does not repair its class 1. Here a plane Pythagorean rotation gives a complementary marked repair, preserving the rhombic-dodecahedral FCC chart and the truncated-octahedral BCC chart *point by point on its integral domain*. It is not a symmetry of the whole Voronoi polyhedron.

## The box move

Let (a,b,c) be a primitive positive Pythagorean triple, with a odd and b even, and put M=max(a,b). For either sign s=±1, replace one coordinate pair (x,u) by
```
((ax+sbu)/c, (−sbx+au)/c).
```
It is eligible exactly when ax+sbu≡0 mod c: invertibility of b mod c and a²+b²≡0 prove the other coordinate integral. Since c and a are odd and b even, each coordinate keeps its parity. Thus the move preserves any fixed parity word, in particular even-sum (FCC) and equal-parity (BCC). The sum of squares stays fixed as well. This also explains the arithmetic cost of rotating: for a prime hypotenuse p the two accepted lines are distinct. A fixed ordered pair of independent uniform residues is eligible with probability (2p−1)/p², and two pairs sharing a coordinate are both eligible with probability (4p−3)/p³. For the latter count, at a nonzero shared coordinate each of its two neighbors has two choices, whereas at zero they must both vanish.

Take x to be a coordinate of maximal magnitude in a vector of square norm Q, after using signed coordinate permutations if needed. If it has one eligible partner then the orbit of zero or one such moves contains a vector with
```
max coordinate² ≤ [(c+M)/(2c)] Q.
```
If the vector has three coordinates and it has two eligible partners, the improved bound is
```
max coordinate² ≤ [(c+M)/(3c−M)] Q.
```
To prove both, normalize Q=1 and set A=a/c, B=b/c. With at least one partner we have |u|≤sqrt(1−x²); with two choose the smaller and gain a factor 1/sqrt(2). In either case write j=1 or 2 accordingly. If x already lies below the claimed threshold, do nothing. Otherwise bound the two rotated coordinates by A x+B sqrt((1−x²)/j) and B x+A sqrt((1−x²)/j). At the claimed threshold x=δ both bounds are ≤δ, by substitution. Above δ they are decreasing, as follows. Each function p x+sqrt(1−p²)sqrt((1−x²)/j) peaks at x²=jp²/(1+(j−1)p²). That peak is at most δ² for j=1,2 and 0≤p≤max(A,B)<1: first use that the peak increases with p, then set p=max(A,B). After cross multiplication the j=2 comparison reduces to (1−p)²(1+3p)≥0, and j=1 to (1−p)(1+2p)≥0. Nonmoved coordinates are also ≤δ: for j=2, δ²≥1/2 so they are bounded by sqrt(1−x²); the same holds for j=1. This proves the stated bound.

For 3–4–5, both constants are sharp for the marked move (even allowing repeated moves with this denominator and signed coordinate permutations): (3,1,0) is stuck up to signs and permutations, as is (3,1,1). Only 3 paired with 1 is eligible, and every integral rotation in that pair just swaps their absolute values. These norms 10 and 11 give the respective ratios 9/10 and 9/11. The same examples multiplied by any power of two, or by any scale coprime to 5, still have no move out of that orbit. The 10 witness is FCC, and the 11 witness is BCC; doubling respectively places either in both lattices. This is not a sharp obstruction for moves with other denominators or for the whole norm shell. Berggren's tree supplies the general allowed rotations. As the ratio of the legs approaches one, the geometric constants improve toward (1+1/sqrt(2))/2 and (1+1/sqrt(2))/(3−1/sqrt(2)), but the integrality condition must still be checked.

## Positive summands, not just a congruence

For five tetrahedral numbers, use F(x)=(x³−x)/6, four reflected indices k±x,k±u, and a singleton. Their value is 4F(k)+F(t)+kQ. For seven octahedral numbers, use O(x)=(2x³+x)/3, six reflected indices k±x_i, and a singleton. Their value is 6O(k)+O(t)+4kQ. The move restores positivity whenever the new offsets have magnitude at most k−2 (tetrahedral F needs index ≥2, octahedral O only ≥1). Thus the marked norm ceilings relative to a given box of radius L improve, for 3–4–5, from L² to (10/9)L² with one partner, or to (11/9)L² in the three-offset box with two. The old parity shell archive answers a different question: which Q have any representation, without observing how a supplied offset tuple sits in the box.

For actual examples with Q≡1 mod 3, take a scale d>0 odd and coprime to 3. Rotate (31d,3d) to (21d,−23d). With k=26d+2 and t=2 this gives five distinct positive tetrahedral summands; the unrotated pair put one index below 2, and Q=970d² exceeds the original L² bound. In the octahedral chart carry along either 6d (FCC) or 9d (BCC), neither changed by the rotation. Use k=26d+1 and t=1. Both have seven distinct positive summands, including the singleton. The corresponding Q are 1006d² and 1051d², both 1 mod 3 and both beyond the original L² bound. Thus the parity-selected 3–4–5 move repairs two infinite families in the ternary reflection's unhelpful residue, without choosing a new center or singleton.

An exact replay over 36 Euclidean Pythagorean parameter pairs and sorted nonnegative vectors with largest coordinate at most 28 checked 18,051 one-partner and 2,619 two-partner instances. The pointwise Pollock selection problem remains: given N, find a center, singleton and a norm presentation with the required eligible partners. None of these marked implications alone gives five tetrahedra or seven octahedra for every N.
