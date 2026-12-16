# At most 36 persistent colors at a double-Gewirtz Moore edge

**Conditional on two Gewirtz marks.** This uses the [product-cycle obstruction and 40-color ceiling](https://github.com/eliottcassidy2000/math/blob/ce48304198740cfda70288e60b19e69bec5e41a6/research/moore57-double-gewirtz-excludes-ranks-55-and-56.md), the [global partition rank bound](https://github.com/eliottcassidy2000/math/blob/c7aa0630c9572de7efd4d3b9c6abecc523446d7e/research/moore57-double-gewirtz-persistent-palette-rank-at-least-63.md), and the [overlap congruence modulo 270](https://github.com/eliottcassidy2000/math/blob/28a525faa6b9e0c308430ba0273c44d11f2353b7/research/moore57-double-gewirtz-edge-overlap-congruence.md). Together they imply **reshuffle rank at least 65 over every field**. The general Moore existence problem is still open.

Call the displacement values 8, 14, 20 respectively L, M, H. A persistent product color permits only LM, ML, MM, MH, HM, HH. Reversing edges stays within the persistent colors and leaves both displacement values unchanged. Every HH pair must be a pair of involutions (the slot cycle test), and only HH pairs can be their own inverse. Thus each of the first five counts is even. Every full star spends 20 displacement units, charging M one and H two.

For m persistent colors, let h,h' count the high colors on each side. The earlier bound was
`m ≤ 40 − max(h+2h', 2h+h')`.

- **m=39:** both h=0 and h'=0, but inversion on an odd number of colors must have a fixed color.
- **m=38 or 40:** the same inequality permits at most a single high color at one end, not both. A high color appearing on one end alone would belong to MH or HM, which have even counts, so neither end can have a high color. The middle colors at the two ends count to at least m together since LL is forbidden. Those counts are each even and at most 20, so at least one end is saturated at 20. Let s count MM pairs (0 or 2). On the saturated end unpersistent switches must all be low. The ordered overlap is then 4480 + 6(8·20 + 6s), i.e. 5440 or 5512. Neither is 400 mod 540.
- **m=37:** inversion requires at least one HH pair. The budget inequality forces h=h'=1. Each end then has exactly 18 middle colors, all paired with lows, and the single HH. Indeed each side has 18 low colors that require 18 middle partners, and the HH has already used two budget units. Both ends are saturated, so the ordered overlap is 4480+6(18·8+2·20)=5584, again forbidden.

Here 4480=560·8 is the baseline per ordered marked row pair. A persistent product with displacement u on the corresponding permutation, and v on its row-index partner, contributes v·(u−8) above that baseline. The exclusion m≥37 gives rank bound 55+ceil((55−36)/2)=65.

## Tight arithmetic frontier at 36 colors

Use counts (a,b,c,d,e,f) in the six allowed types LM,ML,MM,MH,HM,HH. Let (p,q) be their weighted displacement units at the two ends. After counting the persistent contributions exactly, the remaining ordered overlap can add at most 6·56·(20−p) on one side, and similarly for q on the other. This is because every row star has exactly 20−p units left, and only some of those contribute to marked row pairs. The two resulting intervals and congruence at m=36 leave only **18 LM and 18 ML**, no other persistent types, and undirected overlap **2900**. Each full star then has two units left. This is an arithmetic necessary condition, not a claim that this boundary is realizable.

```python
for m in range(36,41):
    got = []
    for a in range(0,m+1,2):
      for b in range(0,m-a+1,2):
       for c in range(0,m-a-b+1,2):
        for d in range(0,m-a-b-c+1,2):
         for e in range(0,m-a-b-c-d+1,2):
          f=m-a-b-c-d-e
          p=b+c+d+2*e+2*f
          q=a+c+e+2*d+2*f
          if max(p,q)>20:
              continue
          l=4480+6*(8*b+14*c+20*d+28*e+40*f)
          k=4480+6*(8*a+14*c+28*d+20*e+40*f)
          lo=max(l,k)
          hi=min(l+336*(20-p),k+336*(20-q))
          for T in range(400,31361,540):
              if lo<=T<=hi:
                  got.append((a,b,c,d,e,f,T//2))
    assert got==([(18,18,0,0,0,0,2900)] if m==36 else [])
```
