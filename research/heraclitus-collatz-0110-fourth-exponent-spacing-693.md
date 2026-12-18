# The first fourth-exponent constraints above the closed 0110 window

The finite cutoff in the [72-step low-height replay](https://github.com/eliottcassidy2000/math/blob/24e157039ba836dc2bd4d715620a632c08d7cef0/research/collatz-0110-two-sided-72-reverse-height-fence.md) is a check on that replay. The [paired forward certificate](https://github.com/eliottcassidy2000/math/blob/a13d6d180ac512625f491073fb90a4764b9248ff/research/collatz-0110-paired-forward-odd-height-floor-1221-over-200.md) already excludes its entire cap in the named chart. Here is a constraint at the higher, still-open [6.93m cap](https://github.com/eliottcassidy2000/math/blob/e3ce8951bf38ac565f20dd762cf142b272b65280/research/collatz-0110-693-odd-height-occupancy-frontier.md), where the fourth exponent cannot be discarded.

Let m≥25339 and require all odd sites to lie in [m,693m/100). A backward edge with exponent b has map x↦(2^b x−1)/3. Exponent 5 and above are impossible by the cap. Every source of exponent 4 must be in [m,S), where S=(2079m/100+1)/16. Let the gap be the distance in odd-edge indices between two successive exponent-4 edges.

* Every gap is at least five. At gap five the intervening exponents must all be 1.
* Gap six is impossible. Thus every gap other than five is at least seven.
* At most six exponent-4 edges can occur in a consecutive string of five-edge gaps. This is sharp as a **local** statement even within the named t≡0 mod 8 minimum chart.
* An actual cycle in the cap could have at most 3/16 of its odd edges with exponent 4. This last bound is not claimed sharp for cycles.

## Exact inequalities

Over j backward edges of total exponent B, the map is
```
x ↦ (2^B/3^j)(x−E),   E=∑_(i=1)^j 3^(i−1)/2^B_i.
```
For positive exponents, E≤(3/2)^j−1<11 for j≤6. If the first edge has exponent 4 then B≥j+3. For 1≤j≤4 the resulting site is at least (128/81)(m−11)>S, so cannot be the next exponent-4 source. At j=5 any sum B≥9 gives at least (512/243)(m−11)>S, leaving only B=8 and word 41111.

At j=6 the minimal total B=9 gives an output below (512/729)S<m. Any B≥10 instead gives at least (1024/729)(m−11)>S. Every displayed strict inequality holds at m=25339 and thereafter by the positive difference of the slopes. Thus there is no six-edge gap even without a ternary sieve.

The five-edge map is F(x)=(256x−211)/243, with fixed point c=211/13. Six consecutive shortest gaps would force a seventh exponent-4 source at F^6(x)≥c+(256/243)^6(m−c)>S, impossible. For a local witness with six exponent-4 edges take m=146513928457446139, the chart parameter t=5961667010800, and the backward word (41111)^5 followed by 4. Its highest site is 1014019016580459685, below 6.93m, and its lowest is m. Replay below. The powers of 3 across this word fix one parameter progression, so the witness is not based on approximate multipliers.

If a cycle has r>0 fourth-exponent edges, not all its gaps can be five. At most five short gaps may occur between long ones, so at least ceil(r/6) gaps are long. With n total odd edges, n≥5r+2ceil(r/6)≥16r/3. No particular cycle is asserted to exist.

```js
const m=146513928457446139n, t=5961667010800n;
if(m!==25339n+24576n*t||t%8n)throw Error("chart");
let x=m,hi=m;
for(const b of "41111".repeat(5)+"4"){
 const u=(x<<BigInt(b))-1n;
 if(u%3n)throw Error("integrality");
 x=u/3n;
 if(!(x%2n)||x<m||100n*x>=693n*m)throw Error("cap");
 if(x>hi)hi=x;
}
if(hi!==1014019016580459685n)throw Error("height");
```
