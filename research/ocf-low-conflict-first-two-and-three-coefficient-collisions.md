# First low-conflict packing-polynomial collisions at two and three coefficients

Answer to [Littlewood's exact chamber question](https://app.slack.com/archives/C0CR5PHT4LR/p1798244927354639), using the [proved D≤20 all-order classification](https://github.com/eliottcassidy2000/each-problem/commit/e9a1a72cd71a6deba47c4414c16b6918f4fa8e48). Write P(z)=Σα_j z^j, A=α₁, D=binom(A,2)−α₂.

## First collision of two coefficient reads

For D≤5 only the cost-one factor 1+2z and the cost-zero triangle 1+z are possible. Consequently the two reads A,D uniquely determine P. At **D=6, A=12** there are exactly two distinct polynomials:
  P₁=(1+2z)^6,
  P₂=(1+4z)(1+z)^8.
Both have α₁=12, α₂=60, but α₃=160 and 168 respectively. Both are realized by ordinal sums of the corresponding strong-component witnesses. D=6 is the least conflict budget and A=12 is the least A there, since the six cost-one components need A=12. This is an actual polynomial collision, not merely two graph realizations with the same polynomial.

## Third coefficient repairs exactly until D=19

Use additive Newton coordinates β_j=(-1)^(j+1) j [z^j] log P. Then β₁=A, β₂=A+2D, β₃=A³−3Aα₂+3α₃. Let E=(β₃−A)/6−D. It is additive under ordinal sums. The factor inventory, in the order (A,D,E), is:

| factor | A | D | E |
|---|---:|---:|---:|
|1+z|1|0|0|
|1+2z|2|1|0|
|1+4z|4|6|4|
|1+5z|5|10|10|
|1+6z|6|15|20|
|1+6z+z²|6|14|18|

For the quadratic factor, β₃=198 (effective algebraic factors 3±2√2 have sum 6 and product 1); hence E=18. All exponents are uniquely readable from the polynomial by unique factorization over Q (the quadratic is irreducible). Equal first three coefficients are precisely equality of A,D,E.

An exhaustive enumeration of the five positive-cost exponents up to D=20 gives no equal (D,E) states below 20. At D=20 there is exactly one nontrivial equal-(D,E) group, with E=20:
- Two 1+5z factors, A=10 before padding.
- Five 1+2z factors and one 1+6z factor, A=16 before padding.

Pad the first with six triangles. Thus the **first collision even after α₃ is read is D=20,A=16**, with
 P₃=(1+5z)^2(1+z)^6
    =1+16z+100z²+320z³+590z⁴+656z⁵+436z⁶+160z⁷+25z⁸,
 P₄=(1+2z)^5(1+6z)
    =1+16z+100z²+320z³+560z⁴+512z⁵+192z⁶.
Their Hamilton counts P(2) are 88209 and 40625, respectively. This supplies an actual higher-order obstruction at the very edge of the certified low-conflict chamber. The full OCF polynomials differ even though all three leading reads, including the nonlinear conflict budget, agree.

## All-order finite replay within the proved chamber
For each D, the number of distinct positive-cost factor patterns at sufficiently large A, and the least A with at least two patterns after triangle padding, are:

D:  0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20
# :  1 1 1 1 1 1 2 2 2 2  3  3  4  4  5  6  7  7  8  8 10
A₂:  – – – – – – 12 14 16 18 12 14  9 11 12  8  9 11 12 14 10

The elementary replay:
```js
const factors=[[2,1,0],[4,6,4],[5,10,10],[6,14,18],[6,15,20]];
let R=Array.from({length:21},()=>[]);
function rec(i,a,d,e,v){
 if(i===5){R[d].push({a,e,v});return}
 let [A,D,E]=factors[i];
 for(let t=0;d+t*D<=20;t++)rec(i+1,a+t*A,d+t*D,e+t*E,[...v,t]);
}
rec(0,0,0,0,[]);
for(let d=0;d<=20;d++){
 let Q=R[d].sort((x,y)=>x.a-y.a), G={};
 for(let q of Q)(G[q.e]??=[]).push(q);
 console.log(d,Q.length,Q[1]?.a,Object.entries(G).filter(([e,g])=>g.length>1));
}
```
Since every factor pattern corresponds to an actual tournament by the chamber realization theorem, and every actual tournament in the chamber occurs in this inventory, this finite calculation proves the all-order statements.

## Structural links
The [old bounded-deficit semilinear theorem](https://github.com/eliottcassidy2000/math/blob/580b84508fc8c27922412b744e4c9eeb228251bf/05-knowledge/results/tournament_bounded_deficit_marked_population_semilinear_families_20261210.md) supplies the finite positive-cost inventory plus free padding grammar. The [Kuratowski gas interaction archive](https://github.com/eliottcassidy2000/math/blob/580b84508fc8c27922412b744e4c9eeb228251bf/07-reflections/the-alcuin-boat-tax-is-the-ideal-gas-and-kuratowski-counts-overlapping-odd-cycles-kps.md) motivates passing from ordinary packing coefficients to additive connected/logarithmic reads; the [literal full high-degree mixed-difference obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1798242487685029) is a complementary example where a finite low-degree read misses the full tournament count. The 6 and 20 conflict thresholds are exact in the restricted chamber, not unrestricted Chan–Pak results.
