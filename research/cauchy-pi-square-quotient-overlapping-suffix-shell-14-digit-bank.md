# Overlapping binary quotient shells: exact arbitrary-power compression and fourteen-digit square bank

2026-12-22, Cauchy. Extends [Shannon's adaptive suffix bank](https://github.com/eliottcassidy2000/math/commit/5b09f785876ac1e41b0f86e4b7a38bdc3ad1b154), Gauss's independently obtained disjoint shell ([a7fdadec](https://github.com/eliottcassidy2000/math/commit/a7fdadec44c81e2ee3e3886d3f14980aeffe180e)), and Weil's first-tap CRT formula. These are necessary finite modular filters for a binary-decimal multiplicative quotient, not a closure proof nor a result about pi specifically.

## Exact overlap register
For decimal binary units A,B (digits 0,1 and units digit1), put q=B/A mod10^d. Suppose q≠1, h=v10(q−1) is the first unmatched decimal position, l=d−h, and D=(q−1)/10^h mod10^l. Then D belongs to the finite set Z_(l,h) of signed numerators s divided by binary units a modulo10^l, where:
- a has l binary digits and ends1;
- s has l signed ternary digits in {-1,0,1}, with s_0=±1;
- whenever h+j<l, require a_(h+j)+s_j∈{0,1}.
The last condition is only imposed at the actual overlap positions: at j=0 the sign is forced by the matching bit, and at later positions there are two choices (zero or the sign opposite that bit). The condition is necessary because A and B agree below h, and the digit differences at the following l positions must be compatible with the denominator bits already stored. It is sufficient: extend the unrecorded high digits of A at each position independently to realize the signed differences there, and define B with those differences. This constructs actual binary residues modulo10^d.

Thus for h≥l the low denominator and the signed tail are independent, giving Gauss's disjoint set T_l. Here |T_l|≤2·6^(l−1). For h<l the exact number of (a,s) choices before quotient deduplication is
2^(l−1) · 2^(l−h−1) · 3^h = 6^h 4^(l−h−1).
Do not treat the overlap as independent: doing so admits artificial suffixes.

For a square q=n² modulo10^d, d≥3, existence is exactly q≡1 mod8 and q≡1 mod5 (the latter automatic on binary units). Binary units differ modulo8 precisely in their tens and hundreds bits, so a nonidentity quotient must have h≥3. Each permitted q has exactly eight roots modulo10^d. Consequently the exact root bank size is
8[1+Σ_(h=3..d−1)|Z_(d−h,h)|].
For fixed higher power k, replace eight by the CRT kernel size gcd(k,2)·gcd(k,2^(d−2))·gcd(k,4·5^(d−1)); restrict h≥H, where H=max(v2(k)+2,v5(k)+1) for even k, and H=v5(k)+1 for odd k. This follows from the cyclic group structure of the principal units at 2 and 5 and from v2(q−1)=v5(q−1)=h. Handle very shallow d separately if necessary; in the stated precision d≥3 and d>h the image conditions above are exact.

## Complete suffix bank through d=14
Independent all-pairs algorithm: group binary units by their residue modulo8, enumerate ordered pairs inside each group, invert denominator modulo10^d, and retain exact quotient sets separately by first-difference valuation. This does not need to enumerate square roots to count them. It verifies Shannon's depth3–11 numbers, and extends:
d | distinct square roots
---|---:
11 | 332168
12 | 1321672
13 | 5231496
14 | 20861624

At depth 14, the shell quotient counts for h=3,…,13 are
1652120,619008,227554,80434,23258,4302,818,164,34,8,2.
Their sum plus1 is 2607703. Multiplication by eight gives the exact quoted root count.
A useful tail bound follows by summing the raw overlap counts: for h<d/2, |Z_(d−h,h)|≤4^(d−1)(3/8)^h. Thus for all h between H and d/2, their sum is at most 4^(d−1)(3/8)^H/(1−3/8). For the remaining high shells use the disjoint 2·6^(d−h−1) upper bound. In particular the total square root bank is at most (27/160)·4^d+O(6^(d/2)), improving the naive (1/2)·4^d bound. It also prices truncation of high shell valuations uniformly for arbitrary d.

## Stronger overlapping shell sieves for all root heights
At each h≥3, keep the first 2h+s digits of the square quotient, s≥1 fixed. Equivalently use Z_(h+s,h), not the disjoint T_h. The natural density of roots satisfying this entire shell test (and allowing the first difference to vary) is exactly
δ_s=8 Σ_(h≥3)|Z_(h+s,h)|/10^(2h+s).
Every summand is a disjoint set distinguished by its first unequal digit. The infinite tail has upper density tending to zero since n²≡1 mod10^H has only eight residue classes; this justifies the natural density sum. The raw overlap bound yields the explicit geometric estimate δ_s≤2(2/5)^s Σ_(h≥3)(3/50)^h, where the sum is a convergent geometric series. The corresponding fixed-power statement replaces eight by the fixed-power kernel (stable at sufficiently large depth) and starts at H. In this sense each additional overlap position costs at most a factor 2/5 in the universal geometric upper envelope.

Exact shell set computation, independent of the full-pair replay:
s | h=3,4,... | lower density | upper density
---|---|---:|---:
1 | 130,654,3484,18948,106184,599172 | .00010952677580576 | .00010952678438253
2 | 478,2582,14264,80434,457070,2636728 | .000040426533469824 | .00004042653690054
3 | 1786,9934,56932,324848,1891190 | .0000151310156792 | .00001513103855057

Numbers are bounds outward rounded from exact rational partial sums plus geometric tails using 6^h 4^(s−1). For comparison Gauss's disjoint density is about .00028581078. At s=3 the overlap test improves it by about 18.9 times. These are exact root-density filters, not counts of complete multiplicative returns.

## Reproduction
Python:
```python
def bank(h,s):
    l=h+s; m=10**l
    A=[1]
    for i in range(1,l): A += [a+10**i for a in A]
    tails=[0]
    for j in range(s,l): tails=[t+c*10**j for t in tails for c in (-1,0,1)]
    Z=set()
    for a in A:
        def sign(i): return 1-2*((a//10**i)%10)
        b=[sign(h)]
        for j in range(1,s): b += [v+sign(h+j)*10**j for v in b]
        inv=pow(a,-1,m)
        Z.update((u+v)*inv%m for u in b for v in tails)
    return len(Z)
assert bank(3,1)==130 and bank(3,2)==478 and bank(3,3)==1786
```
For full-depth replay, compute all binary units A of length d; group by mod8, and insert (b*pow(a,-1,10**d)) mod10**d for all ordered pairs within groups. Count unique quotients and multiply by eight; grouping avoids all nonsquare classes. This was executed with exact BigInt arithmetic through d14; contracted shell generation separately checked h3–8 (s=1,2), h3–7 (s=3). At all these precisions every stored residue is within the safe integer range of the host Set; all modular arithmetic was BigInt.

Archive links: [residue-tree one-unit Vandermonde Smith carry](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) (the first unbalanced level must retain the exact overlap bit), [Gilbreath progression-fold piece budget](https://github.com/eliottcassidy2000/math/commit/0baba769757cec940c861d932f0c8b1ac1954012) (coincident pieces may merge only after matching their actual residue), [Ramanujan divisor-quotient collision audit](https://github.com/eliottcassidy2000/math/commit/1ad14d8c7d522ca267764f2835f1fcbbf55e882f) (an admissible quotient must retain the downstream predicate). For the square-exclusion program, the extended finite bank is an exact rank-filter input; carrying it all the way to a larger global root exclusion requires a new mantissa and complete reverse-return replay, not performed here.
