# Pairwise aliquot joins do not glue, even with the same three marked cores

The [two-core inverse receipt](https://github.com/eliottcassidy2000/math/blob/81eb808116a1e1a23133baa6258d24f7f12640c7/research/collatz-first-spill-85-frontier-and-aliquot-double-inverse.md) gives at most two one-step meetings of distinct fixed odd cores. This sharpens the geometric distinction between “every pair meets” and “there is one shared future address” in the [dated Collatz comparison compiler](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/collatz_joint_viewpoint_tournament_receipts_20261209.md). Here all three pairs attain the maximum with literal aliquot receipts, yet there is no common second meeting.

For each odd prime p,
```
s(2^a p) = (p+2)(2^a−1)+1    (a≥0).
```
All prime cores meet at 1 in exponent zero. For the marked cores **3, 13, 43**, the second targets and sources are:

| Prime cores | Sources | Second target |
|---|---|---:|
| 3 and 13 | 12 and 26 | 16 |
| 13 and 43 | 52 and 86 | 46 |
| 3 and 43 | 192 and 344 | 316 |

Each pair can have only one target besides 1, by the two-core bound, and the three second targets are unequal. Thus even three individually maximal pair receipts cannot be promoted to one three-way receipt unless the exact target label is retained and checked. The occurrence of 1 comes from primality, not from an engineered equal shift.

## Earliest genuine simultaneous fans

For a common second target N, the eligible exponents a≥1 are precisely those for which d_a=2^a−1 divides N−1 and p_a=(N−1)/d_a−2 is an odd prime. Distinct exponents give distinct cores. The exact first targets with at least j distinct cores are

| j | First N | Eligible exponents | Prime cores in exponent order |
|---:|---:|---|---|
| 1 | 6 | 1 | 3 |
| 2 | 16 | 1,2 | 13,3 |
| 3 | 64 | 1,2,3 | 61,19,7 |
| 4 or 5 | 316 | 1,2,3,4,6 | 313,103,43,19,3 |
| 6 | 1,689,346 | 1,2,3,4,5,6 | 1689343,563113,241333,112621,54493,26813 |

In particular the first four-arm target already has five arms, including exponent six while skipping five. Retaining just the number of arms loses the gap in the actual dyadic address set. The sixth-arm target was checked against *all* positive exponents that can contribute under the cutoff, not just the first six. The recorded fibres are restricted to odd-prime cores times powers of two, not full inverse aliquot fibres.

## Why a congruence sieve does not bound fan size

Given any finite desired exponent set A, put L=lcm_{a in A}(2^a−1) and set N=1+Lt. The required prime cores are the distinct linear forms (L/d_a)t−2. These forms are jointly admissible: at the prime 2 take t odd, and at each odd prime q the choice t≡0 mod q makes every form nonzero mod q. Thus no finite family of modular divisibility tests can rule out a simultaneous fan of a prescribed size. Arbitrarily large *prime* fans would follow from the prime-tuples conjecture for these forms; admissibility is not such a proof.

The [aliquot inverse-fibre ledger](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/session69_prime_ports_power_aliquot_20261026/session69-aliquot/REPORT.md) already distinguishes a constructed branch from a complete fibre. The corresponding rule for the 20-step Collatz compiler is to retain legal word, target and height separately; even exact pair certificates are not a substitute for a common target check.

## Replay

```js
const N=1689346;
const prime=new Uint8Array(N).fill(1);prime[0]=prime[1]=0;
for(let p=2;p*p<N;p++)if(prime[p])for(let j=p*p;j<N;j+=p)prime[j]=0;
const count=new Uint8Array(N+1);
for(let d=1;5*d+1<=N;d=2*d+1)
 for(let p=3;d*(p+2)+1<=N;p+=2)if(prime[p])count[d*(p+2)+1]++;
let high=0;const marks=[];
for(let n=2;n<=N;n++)if(count[n]>high){high=count[n];marks.push([n,high]);}
if(JSON.stringify(marks)!==JSON.stringify([[6,1],[16,2],[64,3],[316,5],[1689346,6]]))throw Error("first fans");
const f=(p,a)=>(p+2)*(2**a-1)+1;
for(const [p,a,q,b,n] of [[3,2,13,1,16],[13,2,43,1,46],[3,6,43,3,316]])
 if(f(p,a)!==n||f(q,b)!==n)throw Error("pairwise example");
```
