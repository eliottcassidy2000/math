# Exact Berggren fiber census in characteristic three

The [characteristic-five Frobenius census](https://github.com/eliottcassidy2000/math/blob/46578c96035afe2d95f2f05865504166f2f0fb97/research/berggren-tetrahedral-closure-frobenius-exact-fiber-census.md) has only the parity-allowed types. In characteristic three all five types can occur across extensions, and the marked quotient zeta functions determine their counts exactly.

Put q=3^n and define traces a_n,b_n by
```
a_0=b_0=2, a_1=−2, b_1=0;
a_(n+2)=−2a_(n+1)−3a_n,   b_(n+2)=−3b_n.
```
These are the two elliptic traces in the [explicit characteristic-three closure](https://github.com/eliottcassidy2000/math/blob/c9e77ae8157a377d468106b405b645c108f9e9dd/research/berggren-characteristic-three-artin-schreier-closure-zeta.md). For λ∈P¹(F_q) excluding 0 and infinity, the numbers of factorization types are:
```
(1,1,1,1)   (q−7−2a_n−3b_n)/24
(2,1,1)     (q−3+b_n)/4
(2,2)       (q+1−2a_n+b_n)/8
(3,1)       (q−1+a_n)/3
(4)         (q+1−b_n)/4.
```
At q=3 these are 0,0,1,0,1. At q=9 they are **1,0,1,2,4**, and at q=27 they are 0,6,1,12,7. This is a finite-field law for the actual cross ratio, not the harmonic boundary quadruple or an independent-prime approximation.

## Four marked quotients give four moments

The complete S₄ closure has numerator ((1+2T+3T²)^2(1+3T²)^3). Each of the only two branch values 0 and infinity gives four rational points there. Indeed [the wild inertia](https://github.com/eliottcassidy2000/math/blob/561e06b8a503499c286ee389e21359767f56532b/research/berggren-cross-ratio-characteristic-three-wild-conductor-genus.md) is a point stabilizer S₃, and its normalizer in S₄ is itself, so its decomposition group has no extra residue quotient. The unbranched contribution is (q−7−2a_n−3b_n), with 24 points over a completely split value and zero otherwise.

The actual four-sheet source is P¹ and each branch fiber has the two rational points already displayed by the cross-ratio map (one triple, one simple). Its unbranched contribution is (q−3). The orientation quotient (u²=-λ) is also P¹, with one rational point removed at each branch; the even Frobenius classes thus have total ((q−1)/2).

The cubic quotient that permutes the three named perfect matchings has equation (z³+λz−(λ+1)^2=0). Completing the square in λ gives the elliptic model
```
W²=z³+z²+2z.
```
It has six F₃-points, so its trace is a_n over F_q. At each branch the image of S₃ inertia on the three matchings is transitive, hence one rational point is removed. Its unbranched count is (q−1−a_n). Identity and double transposition fix all three matchings; transposition and four-cycle fix one; three-cycle fixes none.

Writing the five unknowns as x,y,z,w,v in table order, we have (x+y+z+w+v=q−1), (24x=q−7−2a_n−3b_n), (4x+2y+w=q−3), (x+z+w=(q−1)/2), and (3(x+z)+y+v=q−1−a_n). They yield the table. Thus the four-sheet cover, its matching report, its orientation, and the whole marked closure each supply a different needed moment. The geometric group alone cannot give these exact small-field counts.
