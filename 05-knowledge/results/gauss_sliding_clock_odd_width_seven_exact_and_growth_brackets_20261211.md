# Odd sliding clock banks: exact width seven and certified growth at widths nine and eleven

This extends [Shannon's sliding-window deletion dictionary](https://github.com/eliottcassidy2000/math/commit/f387d978a2f7d92ed10f975ecf726e080b4db44a) and [Hadamard's exact width-five rate](https://github.com/eliottcassidy2000/math/commit/55ef1905528bf4d2ae0100f30535460b67566e9b). Work at odd width m=2k-1, cut target m-2, and unrestricted available reach m-1. Count optimal banks on N=m+t sites by a_t.

Each window state has one singleton path color and k-1 pairs; names are made canonical by first appearance. If the front is paired, append either its own color or the current singleton after dropping the front, then canonicalize again. Otherwise there is no successor. This is the actual omitted-bank transfer: paths can be recovered from their omitted edges, and color names carry no multiplicity.

## Width-seven exact series

The first terms are 105,180,300,492,804,1324,2212,3756,6236,10588,18084,30844. The generating function is P(z)/Q(z) with the following coefficient arrays in ascending order, starting at degree zero.
```
P = [105,75,15,117,-333,-467,-9,-1661,-1216,841,-1096,2077,3162,-2624,6371,2773,-5012,11796,821,-4968,26127,-3631,-24921,19130,-26097,-31016,18879,-28330,-38964,39704,-27728,-32064,14912,-4992,8448,72192,15360]
Q = [1,-1,-1,1,-5,1,7,-17,16,25,-28,41,-6,-72,115,-87,-76,204,-203,-28,331,-495,-93,570,-649,204,603,-682,188,920,-1040,320,576,-384,256,512,-1024]
```
The claim does not require Q to be the reduced denominator. The integer proof checks 113 consecutive zero coefficients of Q(z) sum_t a_t z^t after the specified numerator. There are only 105 transfer states, so Cayley-Hamilton makes this an all-length certificate, not a fitted recurrence.

## Growth brackets

The largest strongly connected component and the certified growth bounds (closed intervals) are:
```
m    states   largest SCC   growth factor
7      105        75        [1.723036350, 1.723036351]
9      945       735        [1.819762039, 1.819762081]
11   10395      8505        [1.873360766, 1.873378722]
```
At each of these widths there is one nontrivial strongly connected component, and the remaining singleton components have no loops. The bounds are not numerical eigenvalue estimates: on each component take the positive integer vector (I+A)^240 1 and compare every ordinary A-iterate ratio against the rational endpoints. This bounds the spectral radius by iteration of the componentwise inequalities. The all-ones initial and final data see its largest component, so it gives the growth of bank counts. The nontrivial component contains a self-loop and is strongly connected, hence has a positive Perron contribution with no periodic cancellation at the largest rate. The small-width brackets do not prove that the limiting factor as m grows is two.

## Reproduction details

The whole transfer is generated recursively by appending any old color of multiplicity below two, or the next new color, until m symbols; keep states with exactly k colors. For the stated widths this is canonical with single decimal digits. Build the two successors by the rule above, and use any exact directed SCC algorithm. The integer certificates in the table use the following arithmetic on the resulting component-restricted adjacency list E:
```js
let v = E.map(() => 1n);
for (let h=0; h<240; ++h) v = E.map((e,i) => e.reduce((s,j) => s+v[j],v[i]));
const b = 1000000000n;
const lo = E.map((e,i) => b*e.reduce((s,j)=>s+v[j],0n)/v[i]);
const hi = E.map((e,i) => (b*e.reduce((s,j)=>s+v[j],0n)+v[i]-1n)/v[i]);
```
Take min(lo), max(hi) and divide by b. To check width seven Q, iterate v<-A v from 1 in all 105 states and record the sum at each step. Convolve by Q at t=0 through 149; the terms past t=36 are all zero (113 checks). For t>=37 these convolution coefficients are one scalar observation of successive powers of A on a fixed integer vector. Cayley-Hamilton then forces every later coefficient to vanish as well.
