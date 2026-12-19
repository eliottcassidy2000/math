# The sharp prime-power loss coefficient has a closed form

[Cauchy's corrected coefficient formula](cauchy-wired-smith-exact-cover-load-law.md) for the universal-filler exact-cover gadget is
```
C(P) = max_{1<=b<=P-2} sum_{D=p,p²,...,P} [P/D - (P-1) floor((b+1)/D)/b]_+ ,
P=p^h >=3.
```
Here P−1 is the number of names per candidate set, and b is the defect of the occupied row relative to that number. The amplification over minimum-cover excess is now explicit:
```
C(p^h) = (p^h-1)/(p-1)     for odd p,
C(2^h) = (2^h-1)/2        for h>=2.
```

For odd p, every summand is at most P/D. If 1<=b<=p−2 then every floor vanishes, attaining their sum; if b>=p−1 the first summand strictly loses some of P/p. Thus the complete maximizing defect set is 1,...,p−2.

For p=2 a defect b of odd parity has D=2 summand zero, since the raw value is (b−P+1)/(2b)<0. Its remaining summands total at most P/2−1. An even defect has D=2 summand exactly 1/2, so the total is at most (P−1)/2. At b=2 all floors for D>=4 vanish; every other admissible even b loses strictly at D=4. The binary maximizer is unique.

## Exact finite extremizers and witnesses

With odd p, use m=1+k(P−1) pages sharing one common name, every page with P−2 private names, k>=1. Every page is compulsory and the cover excess is k. In every placement each row defect is 0 or 1, so all denomination deficits equal (P/D)k. Consequently the upper ratio is attained **exactly**, already at excess one.

With p=2, use m=1+k(P−1) pages sharing two common names, every page with P−3 private names, k>=1. Every page is compulsory and cover excess is 2k. Give the two shared names to distinct pages. For D=2 the sum of floor((b_j+1)/2) over rows is m, its maximum; placing both names on one page lowers it by one. All floors for D>=4 vanish for either placement. Consequently the exact optimal loss is
```
(P/2-1)(2k) + max(0, Pk-m) = (P-1)k-1.
```
The ratio is (P−1)/2−1/(2k). At P=4 this recovers the two-spine triangle book. The larger binary coefficients come from increasing the number of private names per page, not from requiring an increasingly large common spine. The result only prices the wired exact-cover gadget; it does not prove the #600 gap.
