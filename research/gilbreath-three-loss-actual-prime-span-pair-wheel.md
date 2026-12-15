# A physical prime-span fence for odd three-loss Gilbreath routes

In the actual prime triangle, an **odd first wall failure with a larger-parent route losing exactly three units** must use a prime above **123524163778709965037692** in its raw collar. If the odd plateau height is composite, that lower bound grows to **41330173189161852799935624132353340**. This is a branch exclusion, not verification of Gilbreath up to those numbers.

## Imported exact information

Use the [ranked row and factor cutoff](https://github.com/eliottcassidy2000/math/blob/1aff76cc4a5ee173581174d3d30165da6e646cf1/research/gilbreath-odd-three-loss-factor-cutoff-from-ranked-odd-row.md) and its [constant integer plateau support](https://github.com/eliottcassidy2000/math/blob/99ea854984e39175de01bb876a3e9549e1815601/research/gilbreath_odd_three_loss_bertrand_lucas_26_bit_certificate_20261214.md). Before its second unit payment, the route is at height H=G−1, where G is the raw marked half-gap. All prime factors of H exceed Q+2, for Q=345744867379. That payment occurs strictly after row Q, so its parent has row r≥Q. Its actual raw supporting interval contains r+1 consecutive half-gaps of the form

    g_i = 1 + H t_i, t_i nonnegative integers.

The least prime beyond Q+2 is q=345744867421 (trial division below). Therefore H≥q, and composite H≥q².

## Small-wheel pair blocks

Use the first L=Q+1 gaps of this supporting interval and pair them consecutively, giving M=L/2 pairs. These primes are all above 37: otherwise, the full L-gap initial segment contains the consecutive pair 37,41, whose half-gap 2 is not 1 modulo H. Above 3, two consecutive t_i=0 are impossible, since three primes spaced by 2 include a multiple of 3. Thus every pair costs at least one in the sum of the t_i. Its **actual prime span contribution** is 4+2H times its cost, in the sense that the pair's span is 4+2H(t_i+t_(i+1)).

For any odd prime p≤37 not dividing H+2, there cannot be p−1 consecutive pairs of cost exactly one. Such a run contains p prime vertices at the pair endpoints, evenly spaced by 2(H+2), and exactly one would be a multiple of p. Partition M pairs into blocks of length p−1. Each block has an extra cost of at least one, independent of the internal ordering of each pair. Thus the span is at least

    2L + 2H (M + floor(M/(p−1))).

If q≤H≤360000000000, some odd prime p≤31 does not divide H+2: the product of the odd primes through 31 is 100280245065, with no multiple in the relevant interval [q+2,360000000002]. Use p−1≤30 and H≥q to obtain exactly the first displayed fence. If H>360000000000, the simpler 2L+2HM bound is already strictly stronger. In the composite case use H≥q² in this simpler bound. These are lower bounds on length; the upper prime endpoint is strictly larger.

This is a short-wheel obstruction on already necessary large *actual* gaps, not a wheel model for the entire prime distribution. It complements the stronger positional [odd-quotient ancestry condition](https://github.com/eliottcassidy2000/math/blob/caec15c9c8cc203564c3b1a12e4cde795b33f3a5/research/gilbreath-three-loss-turns-force-odd-quotient-residue-spread.md). No Cramér-scale estimate is used; Shiu’s [congruent-prime strings](https://doi.org/10.1112/S0024610799007863) concern a different residue condition and do not bound this marked varying-residue chain. A next test is a minimum-cost walk on a combined prime wheel, charging the same pair labels simultaneously instead of using just one missing prime.

## Exact constants

```js
const Q=345744867379n, L=Q+1n, M=L/2n;
function prime(n) {
  if(n%2n===0n) return n===2n;
  for(let d=3n;d*d<=n;d+=2n) if(n%d===0n) return false;
  return n>1n;
}
let q=Q+3n;
while(!prime(q))q++;
if(q!==345744867421n)throw Error("cutoff");
const W=[3n,5n,7n,11n,13n,17n,19n,23n,29n,31n].reduce((x,y)=>x*y,1n);
if((q+1n)/W!==360000000002n/W)throw Error("wheel interval");
const B=2n*L+2n*q*(M+M/30n), C=2n*L+2n*q*q*M;
if(2n*L+2n*360000000000n*M<=B)throw Error("large-H branch");
if(B!==123524163778709965037692n||C!==41330173189161852799935624132353340n)throw Error("span");
```
