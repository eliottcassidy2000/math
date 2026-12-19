# Exact bias of the Rule 30 / Gilbreath commutator at all depths

For this comparison only, the input row consists of independent fair bits. Let D=1+S be absolute difference after reduction modulo two, with right-reading shift S. Let F be the Rule 30 local polynomial x[-1]+x[0]+x[1]+x[0]x[1]. The defect Q is the sum of D^nF(x) and F(D^n x) at site 0, over F₂. This is not a model of actual prime gaps or of the fixed single impulse, and says nothing about predicting either sequence.

**The signed mean E[(-1)^Q]**, for n>0 and p=popcount(n), is
```
2^(-2^p)        n even
0               n = 1 mod 4
-1/4            n = 3
2^(-2^(p−1))    n = 3 mod 4, n > 3.
```
Mismatch probability is half of one minus this value. The even dyadic ladder has mismatch probability 3/8; depth three is the only negative signed mean.

### Proof

Let J be the binary submasks of n. The linear terms cancel; by the binary binomial identity the remaining polynomial is
```
Q = Σ_{j∈J} x_j x_(j+1) + (Σ_{j∈J} x_j)(Σ_{j∈J} x_(j+1)).
```
At even n the chosen adjacent pairs are disjoint. With M=|J|=2^p the expression is Xᵀ(I+all-ones)Y on independent M-bit vectors. The matrix squares to I since M is even. Averaging on Y retains only X=0.

At odd n put r=v₂(n+1), M=2^(p−r), m=2^(r−1). The selected edges form M disjoint paths of 2m edges each: the lowest r bits range freely and consecutive blocks are separated. In each path label the even-position bits U_0,…,U_m and intervening bits V_0,…,V_(m−1). Let L be the sum of all U except the right ends, R the sum except the left ends, and Z the sum of all V. Then the first sum in Q is Σ(U_i+U_(i+1))V_i, and the product is (L+Z)(R+Z)=LR+(L+R+1)Z.

Averaging on V requires each U_i+U_(i+1) to be the same bit z=L+R+1. Telescoping across each path gives L+R=Mm z. At n=1 this would require z=z+1. At every other odd n, Mm is even, so z=1 and each path alternates, with one free starting bit. These U constraints hold with probability 2^(−Mm). If m=1 then M is even and L=R is uniformly random on that slice, so its signed mean is zero. If m is even, L=R=M(m/2) modulo two independently of all starting bits. This is odd exactly when n=3. The residual sign (−1)^(LR) gives the claimed formula.

### Source trail

[Littlewood's all-depth width result](https://github.com/eliottcassidy2000/math/blob/216763611453c0bc427b0689d33fe184b08016dd/research/littlewood-gilbreath-xor-commutation-all-depths.md) proves nonzero defect; this calculation gives its full one-bit distribution for fair inputs. The [Pascal quadratic-pulse atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) motivates averaging one shore first, but rank alone misses the negative sign at depth three. [Euler's staircase defect](https://github.com/eliottcassidy2000/math/blob/a6c61ff7f53a972dfd671f71550858bf5edffe12/research/rule30-transparent-staircase-exact-defect-front.md) likewise cancels shared endpoints, there between actual appended-seed rows rather than between adjacent terms of L+R. The [Gilbreath staircase atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) explains why parity does not certify survival.

Exhaustive replay over all words of length n+2 at every n=1,…,18 agreed.
