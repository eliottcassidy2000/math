# Exact counts and moments of successful two-low triangular-ramp splits

[Shannon's construction](https://github.com/eliottcassidy2000/math/blob/7ed7ac0f6736ac1a83a610729d5cee0e3ec08589/research/shannon-gilbreath-triangular-ramp-infinite-admissible-unit-deficit.md) and [Euler's exact best score](euler-gilbreath-triangular-ramps-exact-depth-profile.md) use two marked high differences. [Hardy counts splits when the depth is divisible by four](hardy-gilbreath-two-mark-ramps-even-depth.md). Here is the full count at every depth and its exact first two dyadic moments.

For depth n≥4 set m=n−1=4a+b. Let U=2^w and V=2^(w−t), where w is the number of 1 bits of a and t is its number of trailing 1 bits (zero at a=0). The number N of oriented splits with both low ramps nonempty and apex H−2 is:

| b | N |
|---:|---:|
| 0 | 2U−2 |
| 1 | 2U+2V−4 |
| 2 | 4U−4 |
| 3 | 6V−6 |

At depth 13 this gives six splits. At the last depth 2^(k+1)−1 of a dyadic block every split works, and at a dyadic depth none works. Reflection pairs the successful orientations without fixed points because a centered split has two complementary Lucas indices which must agree.

## Bit count

The left marker is i=L−1. The permitted window is 0≤i≤m−3, and success means exactly one of i and i+3 belongs to the set S of submasks of m. On the whole integer line this symmetric difference has size 2(|S|−C₃), where C₃ counts the pairs i,i+3 in S. Restricting to the permitted window removes 2(1+bit₀(m)+bit₁(m)), by counting submasks among 0,1,2 at one end and their reflections at the other.

For i=4u+v, adding 3 without a carry is possible only for v=0 and b=3, giving U choices. When there is a carry, admissible low residues number one if b=1, three if b=3, and zero otherwise. The count of upper pairs u,u+1 is U−V: the carry stops at one of the t trailing 1 positions allowed by a, contributing U/2, U/4, …, U/2^t. Together these give the table.

## Exact block moments

Over 2^k≤n<2^(k+1), for k≥2, set j=k−2. The exact sums are
```
Σ N   = 24·3^j − 16·2^j
Σ N²  = (440·5^j − 600·3^j + 232·2^j)/3 .
```
Replace the all-ones mask at the beginning by the one at the opposite end: both have zero count. Now a ranges over [2^j,2^(j+1)−1] and each b occurs. Summing over the trailing run gives ΣU=2·3^j, ΣV=3^j, ΣU²=4·5^j, ΣV²=5^j, and ΣUV=(4·5^j+2·2^j)/3. Expanding the four entries or their squares proves the formulas. The squared coefficient of variation is asymptotic to (55/54)(10/9)^j.

For a fixed n the primorial-cap nonsquare argument makes every counted split individually all-prime admissible. Neither common starting phases across different splits nor actual consecutive primes are being counted. Direct XOR checks on all splits at depths 4 through 4095 agreed with the count, and the two block moments were verified by independent sums.
