# Linear-height finite-chart universality on the rising Collatz packet rail

2026-12-23. Extends Euler's quantitative equally spaced finite-chart returns (7fee91f7891dc199ac2bfd5ee90502d8dc67d5dc) and the Zero-Regiment residual-coherence work. The equal-spacing requirement costs quadratic seed bits in that certificate. Dropping equal spacing, but keeping the same actual integer orbit and all marks, gives *optimal linear seed height* and arbitrary ordered finite lists of chart labels.

## Setup

The accelerated odd packet with valuations (1,2) satisfies x+5 -> (9/8)(x+5). For J>=1, choose x_0=8^J m−5 with m a sufficiently large positive multiple of 2^max(B,3). Then the first J packets are legal, strictly rising, and
  x_i=8^(J−i)9^i m−5, 0<=i<=J.
Low B bits agree with −5 and v2(x_i+1)=2 at every packet endpoint. Write the odd modulus as M=3^v M_0, gcd(M_0,3)=1. Choose m divisible by 3^v and the initial residue x_0=z_0 mod M_0 by CRT; modulo 3^v all x_i equal −5. Put L=ord_(M_0)(9/8), or 1 if M_0=1. On the M_0 chart all residues are exactly z_i+5=(9/8)^i (z_0+5), so the reachable residue orbit repeats with period dividing L.

Let alpha=log_2(9/8), irrational since a nonzero rational log would assert an equality of a power of 3 with a power of 2. Fix shell period K, and a finite alphabet of nonempty open interior mantissa intervals, each with prescribed shell phase modulo K and a residue from this reachable odd-modulus orbit. We can prescribe any finite sequence of these symbols as ordered *subsequence* checkpoints.

## Bounded gaps, not one repeated gap

Track y_i=x_i+5. Then log_2 y_i = 3J+log_2 m+i alpha. On the circle R/KZ, each desired mantissa interval with its shell phase is an open arc. Choose strictly interior closed subarcs with common positive minimum width w and positive margin to the chart boundary. Choose m large enough that changing log_2 y_i to log_2(y_i−5) consumes less than that margin for every i. Such m is in a fixed bounded interval after CRT, independently of J and of the number of desired checkpoints; if the first symbol is required at i=0, adjust log_2 m within the specified arc and shell phase using a sufficiently long interval of fixed length in logarithmic scale, as in Euler's proof.

Let beta=L alpha/K. By the irrational rotation pigeonhole argument pick a fixed h>=1 with 0<delta=||h beta||<w/(2K). Then the points k h beta mod 1, 0<=k<=ceil(1/delta), are delta-dense in the circle (follow steps of size delta, in either orientation, for one revolution). Thus from ANY starting phase the target subarc can be hit after at most that many h-steps.

To find the next checkpoint, first move forward to a positive number of packets <=L having the required odd-residue class, then advance by some k L h with 0<=k<=ceil(1/delta). Residues stay exact, low bits stay marked, and the rotation hits the requested subarc. Hence every next symbol can be realized within the FIXED packet-gap bound
  G=L(1+h ceil(1/delta)).
Set J=RG for R successive requests after the initial symbol, choose the single CRT m and phase as above, and select checkpoints greedily within the certified run. They all refer to the same strictly rising integer orbit. The starting bit length is <=3RG+O(1), where the constant depends on the fixed charts only. In particular R prescribed returns to the same chart need only O(R) bits, not O(R²), when spacing can vary.

This scaling is sharp in order for the repeated packet rail: if J such packets are realized then 8^J divides x_0+5 (integrality after J and gcd(9,8)=1), so x_0+5>=8^J. R strict returns entail at least R packets, hence at least 3R−O(1) starting bits. Thus the optimal seed-bit growth for a fixed chart is Theta(R).

## Exact replay: 101 checkpoints

Use m=22550016, J=13788, M=35, B=8, K=3. The order of 9/8 mod35 is 12, and all times examined are multiples of 12. The one actual seed has 41389 bits. The 101 checkpoint times with mantissa prefix 101 and shell phase 1, low byte 251 and residue 1 mod35 have maximal successive gap 264 packets. The first ten are 0,36,300,336,600,636,900,936,1200,1236; final 13788. Exact replay uses no floating-point phase search:

```js
const m=22550016n,J=13788n,L=12n;
let y=8n**J*m,hits=[];
for(let i=0n;i<=J;i+=L){
 let x=y-5n,bits=x.toString(2);
 if(bits.length%3===1&&bits.slice(0,3)==="101"){
  if(x%35n!==1n||x%256n!==251n||(x+1n)%8n!==4n)throw Error("chart");
  hits.push(Number(i));
 }
 if(i<J)y=y*9n**L/8n**L;
}
if(hits.length!==101||hits.at(-1)!==13788||Math.max(...hits.slice(1).map((x,i)=>x-hits[i]))!==264||(8n**J*m-5n).toString(2).length!==41389)throw Error("fixture");
```

## Meaning

The precise distinction is between a fixed-period return clock and a bounded adaptive hitting clock. The former has the simultaneous Diophantine quadratic estimate; the latter has an order-optimal linear certificate and can realize arbitrary finite sequences of reachable, interior chart symbols along this rail. This is **not** universality of successive packet labels, nor an infinite ascending orbit. It does not refute genuine first-passage or unbounded-height certificates. It does show why replacing a fixed seed by unrelated local representatives, or expecting a finite shell/residue report to enforce descent, is inadequate.

Archive joins: the odd-prime position clock (47d5a08f82cc8895004712dea84c3dd0917ca671) keeps named arithmetic positions; the deep cubic shell phase (02543e9e0b22efe1f84eade5d5628e2d54db3166) distinguishes phase from physical height; the adaptive singleton-versus-cyclic guard budget distinguishes a fixed bank from a hitting policy. The all-radix convex repair theorem (39c96e14f5d71d0d2ea0fc9cbd03ac99f3faa9ee) provides the complementary lesson: local repair works when exterior states remain linear and controllable; here alternate trajectories cannot be substituted for the actual mark, so only subsequence observation is being changed.
