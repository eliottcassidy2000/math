# Defect counts for the two shortest eleven-prime patterns

This is a conditional comparison between the **rejected candidates**, not between the two cleaned-up main counts. Use [Littlewood's exact width-42 classification](https://github.com/eliottcassidy2000/math/commit/0839c736ec840f07bd3d6ad88a9936f13aa75909). Taking the first prime as origin, the two base patterns are

- A = {0,2,6,8,12,18,20,26,30,36,42}, which fails to be consecutive exactly if offset 32 is prime;
- B = {0,2,6,12,14,20,24,26,30,36,42}, which is consecutive but fails the A203069 double-miss test if either offset −6 or −4 is prime, away from the finite prefix.

Define rejected counts F_A(X), F_B(X) over starts up to X. The exact positive-tail descriptions are one 12-tuple for F_A and the union of two 12-tuples for F_B. Let U=A∪{32}, V=B∪{−6}, W=B∪{−4}. All are admissible. The only differing allowed-residue counts are:

| Prime | U | V | W |
| ---: | ---: | ---: | ---: |
| 11 | 1 | 2 | 2 |
| 13 | 3 | 3 | 2 |
| 17 | 7 | 6 | 7 |
| 23 | 11 | 11 | 12 |

Every other prime through 48 agrees by enumeration, and above 48 all offsets within each pattern are distinct, so every other factor agrees. Because all three tuples have the same size, the single-site renormalizations cancel **exactly**. In Hardy–Littlewood singular series, S(V)/S(U)=12/7 and S(W)/S(U)=16/11. The overlap V∪W has size 13, and the fixed-pattern upper-bound sieve makes it O(X/log^13 X) unconditionally, one power of log below the leading size predicted for these defect counts.

Consequently, assuming ordinary leading Hardy–Littlewood asymptotics for these three 12-tuples alone,
**F_B(X)/F_A(X) → 244/77.** If also assuming the leading asymptotics for A and B, the rejection *rates within their own populations* have limiting ratio **3904/1617**. This follows by dividing by the base ratio 21/16. It gives the relative cost of the two hidden conditions without needing a second-order error term for either eleven-prime count. It does not give a second-order expansion of the 21/37 share of cleaned-up counts.

Together with the [conditional covariance for the two B collars](https://github.com/eliottcassidy2000/math/commit/1ef9b68f225af902b73ac1aae399ec9389e392d7), this separates three different effects: how often the core occurs, how often the core is wrongly accepted, and how often the two rejection reasons coincide. The same missing information appears in the [CRT wheel dictionary](https://github.com/eliottcassidy2000/translations/blob/ac6f6b86635fe00f979d457bf8357bc0892e01ef/greedy-integer-permutations/double-miss-collar-crt-correlation.md). The ratios of Euler constants are proved; no prime-tuple infinitude is claimed.

```js
const A=[0,2,6,8,12,18,20,26,30,36,42], B=[0,2,6,12,14,20,24,26,30,36,42];
const sets=[[...A,32],[...B,-6],[...B,-4]];
const primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const table=primes.map(q=>[q,...sets.map(S=>q-new Set(S.map(a=>(a%q+q)%q)).size)]);
if(table.some(r=>r.slice(1).some(m=>!m)))throw Error("inadmissible");
const diff=table.filter(([,a,b,c])=>a!==b||a!==c);
if(JSON.stringify(diff)!=="[[11,1,2,2],[13,3,3,2],[17,7,6,7],[23,11,11,12]]")
  throw Error("factor mismatch");
```
