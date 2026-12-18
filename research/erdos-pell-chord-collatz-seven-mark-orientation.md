# The Pell chord's square drops do not take either oriented seven-lift

**PROVED** for the named Pell/Collatz family and two norm maps. Start with the [Pell chord and width-two poset construction](https://github.com/eliottcassidy2000/math/blob/d928023fbfe7e53a33c2b85615c899f39cd79278/research/littlewood-pell-octant-chord-young-cap-chan-pak-144.md) and the [two factor-seven hexagonal images](https://github.com/eliottcassidy2000/math/blob/0b9409ecba6853a999052ce0f69c44a9ad5465cb/research/erdos-circle-staircase-seven-norm-and-collatz-chord.md). A Pell chord can simultaneously provide a square drop and an exact poset count while the marked drop fails both geometric lifts.

Write R_j+S_j sqrt(2)=(3+2 sqrt(2))^j. Modulo 7, evaluation at sqrt(2)=3 and −3 sends the unit to 2 and 4, respectively, both of order 3. Hence the pairs (R_j,S_j) are exactly (1,0),(3,2),(3,5) in the three successive phases, and S_j² is 0 or 4 mod 7. Also S_j is even.

For either sign σ=±1, set d=S_j², x=4d+σ and y=3d+σ for j≥1. Then x−y=d and 3x+σ=4y, with y odd. These are actual two-halving drops on the two signed rails, not comparable only by congruence. The two oriented Eisenstein images are A: y=3x and B: y=5x mod 7. For *any* integer square drop d the tests become
```
A: d≡−σ (mod 7);
B: d≡ σ (mod 7).
```
Indeed substitution gives respectively −9d−2σ and −17d−4σ. Since −1 is nonsquare mod 7, a square drop can meet at most one oriented image, and it must have d≡1. The Pell sequence has no such rung. In particular both norm maps miss the exact drop 577→433, and both miss its negative-sign analogue 575→431.

What if a square-octant symmetry is allowed to move the marks? Signed coordinate interchanges carry the two slopes into {2,3,4,5} (mod 7). On the plus rail the slope y/x is 1 at j≡0 and 2 otherwise; on the minus rail it is 1 at j≡0 and 4 otherwise. Thus reflective relabeling can rescue a lift at two of the three phases but not at phase zero. A reflection is only a relocation of the marked cell relative to the hexagonal lattice; it does not commute with the affine Collatz update.

The chord and drop also give different modular records. The supporting line is S_j x+(R_j−S_j)y=R_j S_j. Its intersections mod 7 with A and B are obtained by solving (3R_j−2S_j)x=R_jS_j and (5R_j−4S_j)x=R_jS_j. At j≡0 both intersections reduce to the origin, at j≡1 the B intersection is empty while A is nonempty, and at j≡2 both intersections are nonempty. These count possible points on the **supporting line**, not the integer points on the chord segment. The segment itself is primitive. The [width-two poset factorization in the original note](https://github.com/eliottcassidy2000/math/blob/d928023fbfe7e53a33c2b85615c899f39cd79278/research/littlewood-pell-octant-chord-young-cap-chan-pak-144.md) does not require either norm lift; neither the observed failure nor the reflective rescue implies anything about the universal Chan–Pak realization or Collatz descent.
