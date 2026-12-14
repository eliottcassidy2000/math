# Every sufficiently large dyadic cost fits in one prime-free block

**Proved.** For a bank of t≥2 distinct sheet primes with sum S, every cost in (1/2^(t−1))Z at or above 4tS is realizable in prime-free block b=1 alone. The decoder uses a weighted singleton star; neither independent length addresses nor integer filler blocks are needed. On {2,3,5,7} a small exact certificate lowers the sufficient bound to **43/2 = 21.5**, versus the [421¾ independent-block bound](https://github.com/eliottcassidy2000/math/blob/cc749b739ac87665abc662b447cde14f5c05f82b/research/mixed_prime_cycle_trade_eventual_dyadic_saturation_20261214.md). The true cutoff can be smaller.

## Weighted singleton-star norm

Let B be the unit alternating binary cube. Use a positive center cB and one positive single-axis shift per sheet p, multiplying that shifted cube by any positive multiple of p. Call the resulting shift weights w₁,…,w_t, ordered increasingly, and put W=Σw_i and D=2^(t−1). Divisibility and the line sums hold termwise. For each subset E of the sheets put h_E=Σ_(i in E)w_i−max_(i in E)w_i, with h_empty=0. The normalized cost is

    C(c) = W+c − (1/D) Σ_E min(c,h_E).

This is the [singleton-star local comparison](https://github.com/eliottcassidy2000/math/blob/c031c4fdc3facebec77063e714bfa7f506daf492/research/mixed_prime_odd_bank_second_prime_center_witness_20261214.md) with the shifts weighted by multiples instead of the primes themselves. For completeness, when two or more cube contributions share a site, it is in B. Its active shifts are the sheets E whose coordinates there are 1, and they oppose c. Reading along an active shift separates just that one shift from the others and the center. Therefore the sitewise maximum saves exactly twice min(c,h_E) relative to the separate bills, choosing the largest active weight to separate. An inactive direction does no better. Outside B at most one shifted cube contributes at a site and no cancellation is needed. Divide by 2^t to get the formula. This argument also allows ties in weights.

When c≥W−w_t, every term saturates. In a fair subset the weight w_i contributes to h_E precisely when i is included and some later index is included, using a fixed order to break ties. Thus

    C(c) = c + w_t + (Σ_(1≤i<t) 2^(i−1) w_i)/D.

In particular changing the center by one after saturation changes the exact minimum by one, while the binary digits of the fractional part are set by the ordered shift weights.

## Program the fractional part

Place any one sheet last, placing 2 last if it is present. All other sheets are odd. Pick w_i successively as the least positive multiple of the assigned sheet prime strictly larger than w_(i−1) and with the parity which sets bit i−1 of the target residue after subtracting the earlier weighted terms. This is always possible: two successive multiples of an odd prime have opposite parity. A term at a later index cannot change this bit. For the final weight choose just the least multiple strictly larger than its predecessor. Each increment is at most twice the corresponding prime, so w_i≤2S and W≤2tS. At c₀=W−w_t the formula gives C(c₀)≤c₀+W≤4tS. The phase is the prescribed one, hence any target of that phase at or above 4tS is reached by increasing c by an integer. All parameters and the decoder are explicit, and no extra block is touched.

## Reproducible certificate for sheets 2, 3, 5, 7

Write all costs as N/8. Each row below begins a unit-step arithmetic ray: the center shown is W−max(w), and all subsequent integer centers give N+8j. Shift weights in the table are assigned in sheet order, not sorted.

| Phase N mod 8 | Weights in sheet order | Center | N |
|---:|---|---:|---:|
| 0 | ordinary checkerboard | — | 0 |
| 1 | 8,3,5,7 | 15 | 225 |
| 2 | 2,6,10,7 | 15 | 242 |
| 3 | 6,3,10,7 | 16 | 251 |
| 4 | 2,3,5,7 | 10 | 164 |
| 5 | 6,3,5,7 | 14 | 205 |
| 6 | 4,6,5,7 | 15 | 214 |
| 7 | 4,3,5,7 | 12 | 183 |

The seven rays cover every nonintegral target with N≥251. The following bounded enumeration covers every intervening numerator 172≤N<251; multiples of eight come from the ordinary checkerboard. It is a certificate of coverage, not of nonexistence below 172.

~~~js
function numerator(w,c) {
  let loss=0;
  for(let mask=0;mask<16;mask++){
    let total=0,max=0;
    for(let i=0;i<4;i++)if(mask>>i&1){
      total+=w[i];max=Math.max(max,w[i]);
    }
    loss+=Math.min(c,total-max);
  }
  return 8*(w.reduce((s,x)=>s+x,0)+c)-loss;
}
const rays=[
 [225,[8,3,5,7],15],[242,[2,6,10,7],15],[251,[6,3,10,7],16],
 [164,[2,3,5,7],10],[205,[6,3,5,7],14],[214,[4,6,5,7],15],
 [183,[4,3,5,7],12]
];
for(const [n,w,c] of rays)
  if(c!==w.reduce((a,b)=>a+b,0)-Math.max(...w)||n!==numerator(w,c))
    throw Error("ray");
let seen=new Set();
for(let a=1;a<=5;a++)for(let b=1;b<=4;b++)
for(let d=1;d<=4;d++)for(let e=1;e<=4;e++)
for(let c=0;c<=23;c++)seen.add(numerator([2*a,3*b,5*d,7*e],c));
for(let n=172;n<251;n++)
  if(n%8&&!seen.has(n))throw Error("missing "+n);
~~~

Scope: saturation of normalized **minimum** padded degrees in the cycle model. No claim about the unrestricted graph problem #600.
