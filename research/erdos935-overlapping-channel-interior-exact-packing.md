# Overlapping ramification channels force genuine interior splits

The [weighted isolated-channel LP](https://github.com/eliottcassidy2000/math/blob/e31453e66f4fabf5a92abceda5cfb7955829d761/research/erdos-higher-full-minimal-degrees-weighted-isolated-channels.md) minimizes by halves or by leaving one payer out. [Hardy's mixed channel](https://github.com/eliottcassidy2000/math/blob/0bcdbd6aa2253b18f4d628c03b38608647ab3634/research/hardy-erdos935-ramification-hypergraph-fractional-covers.md) shows mixed slots can save mass. When a mixed remainder is available at two sites, the optimizing **sharing of a single comparison degree across sites** can itself be genuinely interior. There is no finite set of universal share values.

## A three-site family

Take odd primes p<q, threshold r=pq, and site menus `{1}, {1}, {p,q}`. Write x_A,x_B for the raw log amounts of remainder 1 at the first two sites, and y,z for raw amounts of remainder q,p respectively at C. The minimal degrees are p and q. Normalize per-degree right-hand sides to U=log F_p/(p−1), V=log F_q/(q−1), dropping bounded additive errors as usual for the leading LP. The three pair tests for p are
```
x_A+x_B>=U,   x_A+y>=U,   x_B+y>=U;
```
for q replace U,y with V,z. The cost is (r+1)(x_A+x_B)+(r+q)y+(r+p)z.

Average A and B, which preserves feasibility and objective, and write x for their common value. Then y=(U−x)_+, z=(V−x)_+ are optimal at any fixed x>=max(U,V)/2. Up to min(U,V) the derivative of the cost is 2−p−q<0. Above min(U,V) and below max(U,V) the derivative is either r+2−q or r+2−p, both positive, and remains positive beyond that. Consequently the exact minimizer in x is
```
x=max(min(U,V), max(U,V)/2).
```

In the strict middle regime V<U<2V (eventually realized when p<q<2p−1), the full optimum is unique:
```
x_A=x_B=V,   y=U−V,   z=0 .
```
To certify uniqueness directly, place weights (r+q)/2 on each of the two normalized p-edges to C, and (r+2−q)/2 on each of the two normalized q-edges to C. Their sum uses the exact x_A,x_B,y capacities and leaves z capacity strictly slack. Positive dual weights force the four equations and z=0. This also gives the coefficient lower bound in the bounded-discard stratum, with exact exponents
```
product A_i >> F_p^((r+q)/(p−1)) F_q^((r+2−q)/(q−1)).
```
This follows by the [residue-resolved assembly](https://github.com/eliottcassidy2000/math/blob/142915adc449df653d48ea8bb8745eb52c6fe1ae/research/erdos-higher-full-residue-resolved-ramification-packing.md); to apply outside the log box a single sufficiently large coefficient suffices.

In the leading unit-right-hand-side LP, the p-loads are ((p−1)/(q−1),(p−1)/(q−1),1−(p−1)/(q−1)). The first two lie strictly between one half and one, and their denominators are unbounded along successive prime pairs with q/p→1: these distinct-from-one fractions tend to one, which no fixed denominator bound permits. Concrete example p=5,q=7 gives r=35, leading p-loads (2/3,2/3,1/3) and cost exponent 31/2. The same principle applies at r=12 with menus {1},{1},{4,9}: the p-loads for degree three are also (2/3,2/3,1/3), and the exact bound is F_3^8 F_4^(10/3), certified by unnormalized edge weights 4 and 5/3 each, respectively, on the two edges to C.

The [shared-height card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-height/README.md) keeps one global height amid local observations; the [independent remainder channels](https://github.com/eliottcassidy2000/math/blob/165ebc4c0ea46c53210f99fbe873e4c60ef0b598/research/erdos-higher-full-independent-prime-remainder-channels.md) allow separate accounting only when no remainder pays two obligations. The present example shows why even a fixed degree has no universal finite palette of optimal shares once a remainder is shared. It does not realize the optima at integer starts or settle #935.
