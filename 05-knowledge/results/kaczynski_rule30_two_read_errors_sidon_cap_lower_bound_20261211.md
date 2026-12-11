# Two read errors cost sixteen linear parities in the eight-cell latch

2026-12-11. Use Euler's noisy parity-sketch reduction for the immediate-pulse/never-pulse menu at deadline seven on the adversarial eight-cell crop, as [in the one-bit latch](shannon_rule30_one_bit_unlimited_pulses_wide_20261211.md). Every nonzero row difference has opposite forced responses, so a fixed linear sketch robust to two flipped outputs is exactly a binary dimension-8 linear code of minimum distance at least five. The optimal length is **16**. The nonlinear selector instead needs exactly five repetitions against two flips. The code parameters are classical ([Grassl's table](https://www.codetables.de/BKLC/BKLC.php?k=8&n=16&q=2)); here is a self-contained cap/Fourier proof of the sharp lower bound and a short verified construction.

## Sixteen outputs

For an eight-bit input polynomial m, use the sixteen coefficients of

    m(x) (x^8+x^5+x^4+x^3+1)

over F₂ as its sixteen parity outputs. No reduction is needed. The map is injective, and its minimum weight is five: this literal replay checks all nonzero inputs.

```js
const g=313; let d=16;
for(let m=1;m<256;m++){
 let x=0;for(let i=0;i<8;i++)if(m>>i&1)x^=g<<i;
 let w=0;for(;x;x&=x-1)w++;
 d=Math.min(d,w);
}
if(d!==5)throw Error("distance");
```

## A putative fifteen-output sketch creates an impossible bent map

Appending zero outputs reduces every shorter case to length fifteen. If a [15,8,5] linear code existed, take its rank-seven parity-check matrix and adjoin zero to the fifteen distinct columns. They form a set S of 16 elements in F₂^7 with all 120 unordered pair sums distinct: a collision would give a dependency of at most four original columns. There are seven remaining nonzero vectors R, the missing pair sums.

For any nontrivial character chi, write F=sum_(s in S) chi(s). Then

    F² = 14 - 2 sum_(r in R) chi(r).

Since F is even and F²≤28, this leaves F² in {0,4,16}. Parseval gives sum_(chi not trivial) F²=1792. For the fourth moment, the number of ordered pair-sum collisions is 16²+120·4=736, giving sum_(chi not trivial) F⁴=128·736−16⁴=28672. If A and B count the nontrivial characters with squares 16 and 4, these two equations imply A=112 and B=0.

Consequently characters trivial on all of R (equivalently those for which the sum on R is 7) number 16, including the trivial character. So R spans a subgroup H of size eight and R=H−{0}. The set S has distinct images in the 16 cosets of H and hence is the graph of a map f:F₂^4→F₂^3 after choosing a complement. Every nonzero first-coordinate difference occurs in the pair-sum list with all eight possible second coordinates, exactly once unordered. Thus for every a≠0 the eight values f(x+a)+f(x) occur twice each as x runs through F₂^4.

For each nontrivial character eta of F₂³ this means eta(f(x)) has all nonzero shift autocorrelations zero. Squaring its sum over x and grouping by shifts gives 16. Hence each of the seven nontrivial character sums is +4 or −4. Fourier inversion on the target would now give, for every b,

    8·#{x : f(x)=b} = 16 + 4(sum of seven signs),

which is 4 modulo 8. Contradiction.

This shows exactly where the length-15 Hamming bound falls short: the hypothetical seven missing differences are forced to be one subspace, and the resulting output fibers have impossible integer sizes. Five nonlinear repeated answers are optimal because opposite forced responses require distance five between their encoded outputs.
