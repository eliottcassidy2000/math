# One A000568 outer diagonal reads all odd prime-power directions

The previous [cycle-perspective theorem](shannon-a000568-cycle-perspectives-exact-periodic-outer-diagonals.md) proved the normalized marked-cycle strip
```
B_r(j) = b(j+r,j)/2^((j-1)/2)
       = sum_(mu odd partition r) 2^(t(mu)+sum_{l in mu} gcd(j,l))/z_mu
```
has least period L_r = lcm of odd lengths <=r. Previously we only knew that the nested bank of prime-power widths recovers gcd(j,L_r). In fact **a single strip of width r already recovers the entire divisor register**, and in a definite lexicographic order. This holds for every r, not just small numerical ranges.

## Lexicographic theorem

For two odd cycle lengths x,y, compare their divisibility bits 1[p^a|x] and 1[p^a|y] on the odd prime powers <=r, sorted increasingly. The order of B_r(x) and B_r(y) is exactly the order at the first unequal bit. If they agree on every bit, B_r agrees. In particular the number of distinct normalized strip values is tau(L_r).

### 1. Uniform tournament mass estimate

Set R_s = s!*T(s)/2^binom(s,2), the mean automorphism order of a labelled uniform tournament. We need only R_s<=2 for all s, and R_0=R_1=1. For s<=15 the exact published A000568 values in the Davis script verify R_s<=3/2. For s>=16, a nonidentity permutation fixing any tournament has odd cycles. Its support has m>=3. Every pair meeting the support has orbit length at least3 under that permutation: a pair fixed setwise would either fix both endpoints or transpose them, impossible for a pair meeting the support and an odd-order permutation. Hence at least (2/3)*(binom(s,2)-binom(s-m,2)) bits are lost relative to the identity. There are at most s^m such permutations. Consequently
```
R_s - 1 <= sum_(m=3..s) s^m * 2^(-m(2s-m-1)/3)
        <= sum_(m>=3) (s*2^(-(s-1)/3))^m <= 1/4
```
since s*2^(-(s-1)/3)<=1/2 for s>=16. This proves the required uniform upper bound.

### 2. First differing cycle length pays for all later adverse changes

Suppose d=p^a is the first differing prime-power bit, with d|x and d not dividing y. Therefore gcd(x,l)=gcd(y,l) for all odd l<d, and gcd(x,d)=d, gcd(y,d)<=d-2. Write s=r-d. The single cycle d with s fixed points has maximal contribution at x
```
W_d= 2^((d-1)/2+d+2s+binom(s,2))/(d*s!).
```
The gain of this term in B_r(x)-B_r(y) is at least 3W_d/4. Every adverse term (negative difference) must involve some cycle length ell>=d+2.

Bound the total at y of all partitions containing a cycle length ell=d+h, h positive even. Mark one such cycle, which can only overcount. Removing it, the other s-h vertices form an arbitrary odd partition. Cross gcds from the removed cycle and from the named j-cycle readout are each <= the sum of the residual cycle lengths. Thus the entire adverse mass of such ell, divided by W_d, is at most
```
(d/(d+h)) * R_(s-h) * s^(falling h) * 2^(-hs+h²/2).
```
Sum over even h>=2 up to s. For s<=1 there is none. For s=2,3 only h=2 occurs and R_(s-h)=1, so the sum is <=1/2 or 3/8. For s>=4 use R<=2, drop d/(d+h)<=1 and write f_h(s)=s^(falling h)*2^(-hs+h²/2). For fixed h>=2, f_h(s+1)/f_h(s)=(s+1)/(s+1-h)*2^-h<= (h+1)/2^h<1 when s>=h. Therefore
```
sum_h f_h(s) <= f_2(4)+f_4(4)+sum_(even h>=6) f_h(h)
             <= 12/64 +24/256+ (720/2^18)/(1-1/256)
             < 0.285.
```
The tail ratio f_(h+2)(h+2)/f_h(h)=(h+2)(h+1)*2^(-2h-2) is <1/256 for h>=6. Total adverse mass <0.57 W_d, strictly less than the positive 0.75 W_d from the first differing term. This proves lexicographic ordering and injectivity.

Thus one does not need to calculate all possible graphs or even all strips to understand what a width-r value encodes: its levels are the mixed-radix choices of p-adic valuations in the prime-power order, and that order is forced by the dominance of the first relevant diagram. It upgrades the earlier periodicity into a genuine bijective dictionary with divisor states.

Numerical independent checks of injectivity and the lex order through r=30 agree; the proof above extends to every width.
