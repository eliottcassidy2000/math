# At the first 110 spill, a negative shadow rules out fresh rivals of every length with too few odd steps

Extend the [first-spill finite inverse-tree audit](https://github.com/eliottcassidy2000/math/blob/4f808f9a256f3ca4aa40ab2001879f295427b9b2/research/fermat-collatz-negative-110-cycle-first-spill-and-fresh-joins.md). Take x=8^k m−5, m≡1 mod 8 positive. After k repeats of 110 and the first even shortcut the named meeting candidate is y=(9^k m−5)/2. A fresh rival enters on the other incoming edge, so its final incoming step must be odd. The following theorem restricts **this spill only**, not other meeting points.

**Theorem.** For k≥10 every fresh rival starting below x uses at least 2k+1 odd shortcuts, no matter how many even shortcuts it uses. In particular this is not a reverse-tree depth cutoff. For the more refined version below, the available 3-adic shadow budget is 2k+v₃(m) odd shortcuts, with a simultaneous real bound on how much of that budget can be spent.

The immediate odd parent of y is q=3^(2k−1)m−2. Its virtual negative reference is therefore −2, not the negative cycle −5. Reverse a legal candidate arm from q, using E⁻¹(w)=2w and O⁻¹(w)=(2w−1)/3. Along any such arm with h≤2k−1+v₃(m) odd inversions, the negative reference stays an integer: the initial difference is exactly 3^(2k−1)m, even inversion multiplies it by two, and odd inversion spends one factor of three. Each division is therefore legal for the reference as well, and an integral odd inverse has odd preimage. Negative references remain negative throughout.

Write the last reference as −N. In forward order, the magnitudes follow the signed-minus shortcut from N to 2. If L steps include h odds, let R=2^L/3^h. The actual rival start equals
```
z = R·3^(2k−1)m − N.
```
The negative forward route cannot repeat before reaching 2: the latter goes to 1 and never returns. Its h odd inputs are distinct and at least 3. A direct product telescopes:
```
R = (N/2) ∏_(odd source u)(1−1/(3u))
  ≥ (N/2) P(h),
P(h)=∏_(j=1)^h (1−1/[3(2j+1)]).
```
For h=0, the immediate odd parent is already the smallest in that case, and 9^k>3·8^k for k≥10. For N=3 the route to 2 has R=4/3. N=2 is only the empty route. For N≥4 and h≤2k−1,
```
z ≥ (N/2) [P(2k−1)·3^(2k−1)m−2]
  ≥ 2 P(2k−1)·3^(2k−1)m−4 > 8^k m−5.
```
For the last inequality it suffices that (2/3)(9/8)^k P(2k−1)>1. This holds at k=10 by exact integer replay and increases thereafter: the consecutive ratio is (9/8)(1−1/[3(4k+1)])(1−1/[3(4k+3)])>1. The final incoming odd step at y adds one to h. This proves the theorem.

```js
let a=1n,b=1n;
for(let j=1n;j<=19n;j++){a*=6n*j+2n; b*=6n*j+3n;}
if(2n*9n**10n*a<=3n*8n**10n*b)throw Error("spill bound");
```

For v₃(m)>0 the same argument applies with the candidate h in place of 2k−1, as long as h≤2k−1+v₃(m) and (2/3)(9/8)^kP(h)>1. Since P(h) is of order (1+h)^(-1/6), the second condition permits h up to a fixed positive constant times (9/8)^(6k) if the ternary reserve in m is that deep. This is an exact route rejection based on the same attached integer, not an assertion that the reserve is typical. Nor does the bound rule out the reported longer rivals beyond the spent shadow.

## What actually transfers to aliquot receipts

This uses the same distinction as a divisor box: separate a cheap modular filter from the exact incoming factor record and its height order. For a fixed composite core K write A=s(K)>0 (aliquot sum), B=σ(K). If q,r are distinct new primes coprime to K, the exact target Y=s(Kqr) satisfies
```
(Aq+B)(Ar+B)= AY+KB.
```
This is the fixed-core version of the [archive's factored aliquot inverse](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/aliquot_divisor_overlap_20261028/THEORY.md). Among admissible factor pairs U≤V at a fixed target, the smaller source Kqr corresponds *exactly* to a smaller left factor U: the product UV stays fixed, and Kqr=K[UV+B²−B(U+V)]/A² decreases as U+V grows. Thus the aliquot competitor lookup has a certified ordered search cut too, but its legality is divisibility and primality, rather than inverse affine parity. For K=4 the distinct sources 708=4·3·59 and 988=4·13·19 meet at 972. The pairs (16,184) and (46,64) both multiply to 2944, with the smaller left factor certifying which source is smaller. The one-fringe core K=20 row has A=22 and B=42: adding a new prime q gives s(20q)=22q+42. Its slope is a labeled branch, not an identification with the 20-step Collatz compiler. Finally a mod-19 table seam can keep the same residue while the negative shadow or divisor factor witnesses differ; it is a filter, not a receipt of a common orbit vertex.
