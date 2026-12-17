# Septic shell inversion also works at the next two exact loss levels

Extend the [septic dyadic coordinate](https://github.com/eliottcassidy2000/math/commit/729514c27300eb0ab9ed8506f992658650461ca8) and the [odd-class extension](https://github.com/eliottcassidy2000/math/commit/92fb3901eabf582ef7f1558a3df19a0e611afab3). Put U=1+8z, and set R(U)=P₇/P₁ with common amplitude canceled. The loss on z for the centred read R(1+8z)−R(1) is constant exactly in these classes:
```
m ≡ 1,7 mod 8: loss 6
m ≡ 13 mod 16: loss 7
m ≡ 21 mod 32: loss 8.
```
Each listed map, divided by the stated power of two, is a bijective isometry of Z₂. The remaining odd classes have no constant valuation loss on the whole disk. This is a claim about the squared address, not its sign or the full noisy bank.

Direct expansion gives
```
[R(1+8z)−R(1+8w)]/[8(z−w)]
  = L + 8(73−21m)(z+w)+64(z²+zw+w²),
L=105m²−672m+927.
```
For m≡5 mod 8 the last two terms are multiples of 64. The values of L modulo 64 at m≡5,13,21,29 mod 32 are respectively 0,16,32,48. This proves the two new fixed losses. If m≡5 mod 32 the normalized secant after dividing the displayed right side by 64 is L/64+z²+zw+w² modulo 2, since (73−21m)/8 is even there. It differs between the even/even and odd/odd sectors, so distances cannot all lose the same number of digits.

For m≡3 mod 8, L modulo 32 is either 0 or 16 and 8(73−21m) is 16 modulo 32. Thus the divided differences already split at that precision between z+w even and odd, so this class also has no global constant loss. The original classes 1 and 7 follow from L≡8 mod 16 and the other terms vanishing modulo 16. As usual an isometry is surjective at every finite level by counting, hence supplies digit-by-digit inversion.

For a concrete triangular dimension in the new loss-seven class, m=45 has m≡13 mod 16. The quartic already decodes there with fewer digits; the point of tracking the higher precision is to know exactly what the septic contributes if the quartic channel is absent or corrupted.
