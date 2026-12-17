# A closed mixed-fault budget for the five exceptional million-append witnesses

Use the same five positive deep-charge demands (1,1,1,2,2) as the [million-append noisy parity audit](https://github.com/eliottcassidy2000/abstract-structures/blob/7b5e2cce299309607fb12249c924042dbcb3117e/research/gilbreath-million-sharp-parity-read-depth.md). Let f=2b+e for b wrong deep parity reports and e flagged erasures. The exact smallest fixed bank size is

    f+2+max(0,ceil((f−9)/4)),   depths 146…511,   for 0≤f≤37;
    f+2+max(0,ceil((f−57)/4)),  depths 146…2048,  for 0≤f≤269.

The longer depth horizon uses the [five local prime-index windows](https://github.com/eliottcassidy2000/math/blob/a4fe1f847597ee32450d55fe76691340209e3170/research/gilbreath-million-append-fault-bank-and-shared-raw-reads.md), not a longer actual-prime verification cutoff. The raw gaps and shallow exact computation are trusted as before; noise is on the final deep parity reports.

## A missed witness costs one unit

Each physical depth is a five-bit column. Call its zero positions its misses. At size N=f+2+s the first three witnesses can each miss at most s+1 selected columns, and the last two can each miss at most s. So the total miss allowance is 5s+3. If A is the number of all-one columns available, every other selected column costs at least one miss. In particular N≤A+5s+3, giving s≥ceil((f−A−1)/4), and of course s≥0.

This bound is achieved whenever there are enough singleton-miss columns to spend each allowance separately. Select the A perfect columns and the requisite s+1 or s columns missing just the named row, then omit any unused capacity. This produces a bank of the exact required size. The relevant counts are:

| Latest available depth | Perfect | Miss 1 only | Miss 2 only | Miss 3 only | Miss 4 only | Miss 5 only |
|---:|---:|---:|---:|---:|---:|---:|
| 511 | 8 | 14 | 8 | 11 | 15 | 14 |
| 2048 | 56 | 54 | 54 | 62 | 68 | 64 |

Thus this construction works through s=7 and s=53 respectively, giving precisely the two ranges above. At the final budgets f=37 and f=269, all miss capacities must be spent and each chosen nonperfect column must miss exactly one row. The exact results are:

| Available depth | f | Reads | Earliest possible last depth at this size | Number of minimum banks in the full available band |
|---:|---:|---:|---:|---:|
| 511 | 37 | 46 | 459 | 10,942,967,435,400 |
| 2048 | 269 | 324 | 2038 | 1,115,395,218,274,323,741,515,356,796,369,326,080 |

At saturation the earliest last depth is the latest among the last required members of the six profile classes, and the count is the product of their binomial coefficients.

## Exact clean-cardinality counts without a five-counter search

For s=0 retain only columns which are ones on the last two witnesses. Let h_M count such columns whose misses on the first three are M⊆{1,2,3}. The generating polynomial of all valid banks at size f+2 is

    (1+t)^h_empty · Σ_(pairwise disjoint families J of nonempty M)
                         t^|J| ∏_(M in J) h_M.

The coefficient of t^(f+2) is the number of banks. There are only 15 families to test (including the empty family). The last feasible f at s=0 is 9 or 57; in the shorter band the new earliest depths at f=8 and 9 are 434 and 448. The earliest depth at f=57 in the longer band is 2025.

### Replay of the profiles

Run the linked local-prime reconstruction through the definition of A (depth offsets start at 146). These checks then suffice for the main table:

```js
const M0=[0,1,2,4,8,16], choose=(n,k)=>{
 let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;
};
for(const [cap,s,counts,height,total] of [
 [511,7,"8,14,8,11,15,14",459,"10942967435400"],
 [2048,53,"56,54,54,62,68,64",2038,"1115395218274323741515356796369326080"]
]){
 const V=M0.map(m=>A.flatMap((x,i)=>x===(31^m)&&i+146<=cap?[i+146]:[]));
 const C=V.map(x=>x.length),K=[C[0],s+1,s+1,s+1,s,s];
 if(C.join()!==counts||Math.max(...V.map((x,i)=>x[K[i]-1]))!==height||
    String(C.reduce((t,n,i)=>t*choose(n,K[i]),1n))!==total)throw Error("profiles");
}
```

This is a finite certification-cost statement on the same five witnesses, not a statement about new primes or the unrestricted conjecture.
