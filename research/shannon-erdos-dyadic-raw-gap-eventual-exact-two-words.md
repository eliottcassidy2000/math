# Exactly two words tie for the least raw seam gap at all large depths

[Cauchy's exact Perron constant](https://github.com/eliottcassidy2000/math/blob/453dac85276f3e199bfd4109b02f9dafe6df3c31/research/cauchy-erdos-dyadic-raw-gap-exact-perron-constant.md), combined with [Heraclitus's bounded-end localization](https://github.com/eliottcassidy2000/math/blob/35cdaf172e4beaf375d71b848b1a1fb0df8ae308/research/heraclitus-erdos-omission-sharp-nonzero-dyadic-seam-gap.md), yields an eventual *exact* classification. For all sufficiently large L=m−2 the minimizing marked start is (1,0), row (0,4,0). The only two minimizing words are
```
B^(L−2) AB  and  B^(L−5) ABBAB.
```
They have exactly the same raw signed numerator, not just the same leading Perron constant. No explicit starting L is asserted.

## Equality in the Perron bound

Use the normalization and notation of Cauchy's proof. At the input to a bounded suffix, the Perron row is ℓ=(1/λ,1,4/λ²), and the normalized maps are A/λ,B/λ. The global suffix minimum is attainable only with terminal AB; its value is 16u/λ² from the row immediately before that pair. Thus it attains the optimal constant exactly when u=1/λ at that row.

Track three equality bits U=[u=1/λ], V=[v=1], S=[u+w=λ/4] for the three lower bounds. The update under normalized B is (V,S,U∧V), and under normalized A it is (0,0,U∧V). The last component follows because both maps give u'+w'=(4u+v)/λ; the first two A components are strict because 4,6>λ. The three bits start at (1,1,1). Any first A forces (0,0,1). Successive B's then give (0,1,0), (1,0,0), (0,0,0); an additional A anywhere before the last of these states kills all remaining bits. The zero state is absorbing. Therefore the pre-AB word has U=1 precisely if it consists solely of B's or is B*ABB. This gives the two complete word forms. Cauchy's prefix equality condition independently forces the pure-v mark and no initial A.

The localization theorem gives a fixed finite family of end templates for all large minimizers. Every template with strictly larger Perron constant loses eventually, uniformly over this finite set. The optimal templates above are valid nonzero words for large L. This promotes equality of the limiting calculation to exact optimality after finitely many depths.

## Exact tie and recurrence

Use unnormalized rows for the actual numerator. For any row x=(u,v,w),
```
x AB g = −16u,
(x ABB)_u = 16u+4v = (x BBB)_u.
```
Thus x ABBAB g = x BBBAB g identically. Taking x=(0,4,0) B^(L−5) proves the two exact ties. The minimum itself is
```
R_L = 16[(0,4,0) B^(L−2)]_u
```
for all sufficiently large L. Hence it obeys the exact order-three recurrence R_(L+3)=4R_(L+1)+16R_L on that tail. The generating sequence on the right, starting at L=2, begins 0,64,0,256,1024,1024,8192,20480; the early zeros are not claimed to be minima.

Three archive lenses: [simplicial Rédei and tribonacci modes](https://github.com/eliottcassidy2000/math/commit/4f7305781218386182a680f7e11c0bd2b45408a9) distinguish recurrence from Perron projection; [exact marked perspective](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) keeps a short named read; [coherence versus cost](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) motivates separating the tie at the cost level from an actual equality of the compared rows. This is the reference seam model only.
