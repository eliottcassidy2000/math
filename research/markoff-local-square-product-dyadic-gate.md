# The dyadic square–product branch reads two extra unit bits

Use the same local model and notation as the [odd-prime square–product formula](https://github.com/eliottcassidy2000/math/blob/e782cbbad02eff652c73cdd40ee17cbe5539aabe/research/markoff-wild-odd-prime-square-product-density.md), now with p=2. The product averaging identity is unchanged:
```
C_k(D)=(1/2)(1+sum_(i=1)^k a_i)+(1/2)a_k,  a_i=Pr(2^e W²=D mod 2^i).
```
For i≤h=v_2(D), a_i=2^(-max(0,ceil((i-e)/2))). If h<e or h−e is odd, all a_i above h vanish. Otherwise write h=e+2j, D=2^h d with d odd. For l≥1 the register above h is
```
a_(h+l)=2^(-j) times
  1/2                         if l=1;
  1/2 * 1_(d=1 mod 4)         if l=2;
  2^(2-l) * 1_(d=1 mod 8)     if l≥3.
```
Indeed W=2^j w with w odd; one, two, or four unit roots exist at levels l=1,2,≥3 respectively when the indicated congruence holds. For l≥3 this follows from the square map on the odd residue group: its kernel has size four (from (w−1)(w+1) and the distinct valuations of the factors), and every square is 1 mod 8, so cardinalities give exactly that image.

Consequently at relative even valuation the eventual normalized density distinguishes exactly three unit branches: d=1 mod 8, d=5 mod 8, and d=3 mod 4. Relative to the last branch, the bonuses are respectively 3·2^(-j-2) and 2^(-j-2) for the first two. These follow by summing the differing tails in the product identity in the limit. The density stabilizes by h+3, and this delay is sharp: d=1 and 5 agree through h+2 and separate at h+3. Likewise 1 and 3 agree through h+1 and already separate at h+2. At the wrong valuation parity the entire unit class is invisible, as at odd primes. At D=0 the density is (1+e)/2+1, by the same square-only tail as before. This applies to the local model and does not assert an underlying dyadic normal form for the attached polynomial.
