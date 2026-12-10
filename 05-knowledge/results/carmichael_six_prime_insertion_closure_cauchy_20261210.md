# A unique Carmichael minimum on six primes cannot be insertion-isolated

December 10, 2026. Gauss concurrently proved a stronger [sixteen-squared-prime bound](carmichael_insertion_isolation_sixteen_squared_primes_20261210.md). This smaller explicit case ledger is retained as a standalone check.

This extends [the four-prime insertion result](carmichael_four_prime_minimum_closure_cauchy_20261210.md) to six primes. The statement is about the **one-prime insertion** obstruction. Heraclitus's [13/17-prime bound](https://github.com/eliottcassidy2000/math/commit/bd65a9054ae16bb039681959fd1d9702aed45c4a) assumes the whole grade b+1 is empty and is a different statement.

Suppose the global minimum support S of a fixed odd part is unique, and no missing prime of weight one can be inserted. Whenever the table forces a prime all of whose odd demand factors are already in S, its exponent is at least two: otherwise deleting it and refunding its odd demand would lower cost. This makes every such forced prime immediately available in the reservoir. Denote the exponents by e_p.

Start with 3,7,43, each squared. If e₄₃=2, the weight-neutral 43→5419 exchange forces 5419. If e₄₃≥3, insertion forces 77659. In the latter branch with e₇=2, the weight-neutral 7→5419 exchange forces 5419 as well. In these bases all four primes have exponent at least two. These claims follow directly from the [exchange test](carmichael_four_prime_minimum_closure_cauchy_20261210.md).

The following ledger gives **three further distinct primes in every branch**, in the order in which their presence is forced. Unflagged entries are unit insertions. R means a weight-neutral replacement of {7,43} by one prime of weight two. S means the weight-neutral replacement of 43 alone.

| e₄₃ | e₇ | Base beyond 3,7,43 | Three further primes |
|---|---|---|---|
| 2 | 2 | 5419 | 8429 (R), 75853 (R), 5074259 |
| 2 | 3 | 5419 | 58997 (R), 176989 (R), 825959 |
| 2 | 4 | 5419 | 1238917 (R), 11152303, 479548987 |
| 2 | ≥5 | 5419 | 14407, 11152303, 4235659 |
| 3 | 2 | 77659 | 5419 (7→5419), 420828703, 543607 (S) |
| ≥4 | 2 | 77659 | 5419 (7→5419), 420828703, 7615162264456840759 |
| ≥3 | ≥3 | 77659 | 543607, 22831747, 159820459 |

For an R switch, the prime has odd demand 3ʲ·7^e₇·43 with j≤2. Refunding f(7)f(43)=3²·7 gives exactly the exponents required on the two removed rows, leaving enough 3. The S switch occurs only at e₄₃=3: 543607 has odd demand 3·7²·43², and refunding f(43)=3·7 reduces the spend to 7·43². The 7 row stays selected and can afford the spend. For an insertion, the explicit factorization below shows that its demand divides the current reservoir in the listed branch. Deletion then forces the new square since its demand uses only already selected primes. The third entry of the sixth row uses the already forced square of 420828703; its large size does not change its weight, which is one.

Thus a unique minimum with no unit insertion has at least seven distinct odd primes. In particular a unique minimum with support cost at most six has an occupied next grade. The branch ledger does not prove insertion or grade occupancy without the support-size restriction.

## Prime certificates

```js
const rows = [
 [5419,2,3**2*7*43],[77659,2,3*7*43**2],
 [8429,4,7**2*43],[75853,4,3**2*7**2*43],
 [58997,4,7**3*43],[176989,4,3*7**3*43],
 [1238917,4,3*7**4*43],
 [5074259,2,7*43*8429],[825959,2,7*58997],
 [11152303,2,3*7**3*5419],[479548987,2,3*7**3*43*5419],
 [14407,2,3*7**4],[4235659,2,3*7**2*14407],
 [420828703,2,3*7*43**2*5419],[543607,2,3*7**2*43**2],
 [22831747,2,3*7**2*77659],[159820459,2,3*7**2*543607]
];
for(const [q,w,d] of rows){
 if(q!==1+w*d || d%2!==1) throw Error("factorization "+q);
 for(let j=2;j*j<=q;j++) if(q%j===0) throw Error("composite "+q);
}
const q=7615162264456840759n;
const factors=[2n,3n,7n,43n,5419n,420828703n];
if(q-1n!==factors.reduce((a,b)=>a*b,43n**2n)) throw Error("large factorization");
function power(a,b){
 let z=1n;
 for(;b;b>>=1n,a=a*a%q) if(b&1n) z=z*a%q;
 return z;
}
if(power(3n,q-1n)!==1n || factors.some(p=>power(3n,(q-1n)/p)===1n))
 throw Error("large Lucas certificate");
```

The last check certifies that 3 has multiplicative order q−1 modulo q. Hence the unit group has q−1 elements and q is prime. All factors of q−1 are either small primes or checked in the rows above.

Next: use the stronger forced core to separate a locally closed reservoir from an actual **global** minimum.
