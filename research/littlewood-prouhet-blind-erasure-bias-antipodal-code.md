# How much bias can a shorter blind wheel sampler afford?

For the [five-group base-7 Prouhet sampler](https://github.com/eliottcassidy2000/math/blob/337a419b1407e25f33f996ba584646dbd220185a/research/littlewood-prouhet-blind-erasure-exact-binary-wheel.md), exact fairness after any three erasures costs 16 boards. The entire shorter tradeoff is also exact. If at least d boards must give each value of the first unlocked bit, no matter which two or more groups survive, the minimum board counts are

| d | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Minimum boards | 5 | 6 | 9 | 10 | 13 | 14 | 15 | 16 |

For example, 14 boards can guarantee six of each outcome, for TV at most 1/14 from a fair bit. These are equal-weight lists. The bounds hold even if repetitions are allowed; the constructions in this table do not need repetitions. This concerns a sampling budget, not a [literal gcd placement budget](https://github.com/eliottcassidy2000/math/blob/e0a6ccfbb3cbeca405b9619865d2f4e04ffb7d51/research/prouhet-anchor-precision-overlap-sharp-tradeoff.md) or a prime-weighted estimate.

## Exact translation to a binary code

In an M-board list, write each group's first-bit contribution as a column in F₂^M. Erasing groups leaves the sum of the surviving columns, up to a fixed complement. The task is to keep its Hamming weight between d and M−d for every subset of size at least two. A sampler for m groups exists **if and only if** there is a binary linear code of length M, dimension m, minimum distance at least d, and containing the all-ones word.

* Necessity: restrict the column-sum map to the (m−1)-dimensional even-weight space of subset indicators. Each nonzero vector there is an admissible set of survivors. Thus the map is injective, and its image does not meet the all-ones word. Adjoin that word: both a word and its complement still have weight at least d.
* Sufficiency: take a complement to the span of the all-ones word in the code. Assign a basis of it to m−1 groups and pin the remaining group at zero. Every allowed sum includes a nonempty basis combination, so both values occur at least d times. At most one switch group is immobile modulo the first unlocked 2 by the coprimality condition; pin it if present.

After change of basis, a generator matrix of this code has first row all ones. Its columns are (1,x) with x in F₂^(m−1), with multiplicity n_x. Put S_a=Σ_x n_x(−1)^(a·x). The exact condition is |S_a|≤M−2d for a≠0. This is a Fourier bound on the sample design, not an assumption about prime residues.

## Five groups: proof of every entry

Now x ranges over F₂⁴. Parseval gives Σ_(a≠0) S_a²=16Σ_x n_x²−M²≥16M−M². This rules out M=4,5,8,9,13,14,15 for d=1,2,3,4,6,7,8 respectively (for M=15,d=8 the interval [d,M−d] is already empty). Since adding a board does not lower d, it also excludes shorter lengths in each column.

At d=5 and M=12 the Fourier bound is |S_a|≤2. Parseval gives Σ n_x²≤(144+15·4)/16=12.75, so all 12 positions must be distinct. The four missing points lie in an affine hyperplane in F₂⁴. It has a nonzero normal a, and the missing four points give a character sum ±4. The sum on the full space is zero, so |S_a|=4 on the retained set, a contradiction. This is why the shortest list jumps from ten to thirteen rather than stopping at twelve.

For d=1 take an affine basis (five points). For d=2 take the two punctured complementary 2-planes U and V (six points in total). For every nonzero character the sum on their union is ±2. For d=3 take the nine sums u+v with u,v both nonzero; the character sum is a product of two sums, each 3 or −1, with at least one −1. For d=4 take the complement of the six-point set; its character sums are again ±2. For d=5,6,7,8 take the full 16-point space and delete respectively three, two, one, or zero points; each deletion changes a nontrivial character sum by at most one.

```js
const F=Array.from({length:16},(_,i)=>i), U=[1,2,3], V=[4,8,12];
const banks=[[0,1,2,4,8],[...U,...V],U.flatMap(u=>V.map(v=>u^v)),
 F.filter(x=>!U.includes(x)&&!V.includes(x)), ...[13,14,15,16].map(n=>F.slice(0,n))];
const parity=x=>x.toString(2).replaceAll("0","").length%2;
const result=banks.map(T=>[T.length,Math.min(...F.slice(1).map(a=>{
 const w=T.reduce((s,x)=>s+parity(a&x),0);return Math.min(w,T.length-w);
}))]);
if(JSON.stringify(result)!=="[[5,1],[6,2],[9,3],[10,4],[13,5],[14,6],[15,7],[16,8]]")
 throw Error("sampler table");
```

The physical switch construction makes each binary contribution implementable while preserving the marked digit moments. The code says how far an adversarially punctured **synthetic** sample is from fair. Nothing here estimates the prime weighting needed by the triangle-deficit proof.
