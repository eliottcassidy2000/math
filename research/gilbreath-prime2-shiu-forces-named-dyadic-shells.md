# Opposite prime runs force an odd driver in a named dyadic shell

The [right-edge divergence theorem](https://github.com/eliottcassidy2000/math/blob/7860fadcb3221dc18d14f52fc2439b936651ba24/research/gilbreath-prime2-right-edge-odd-budget-diverges-unconditionally.md) uses positive-density constant runs and compactness. Here is a finite refinement that needs only [Shiu's strings of congruent consecutive primes](https://academic.oup.com/jlms/article-abstract/61/2/359/870705). It names the valuation of an odd driver to an interval, not just its existence beyond a cutoff.

Index the odd points starting at 3 by zero, and let a_i=(p_i−1)/2 mod 2. Fix powers of two L=2^k < H=2^ell. A **pair** consists of two disjoint intervals of L consecutive indices on which a is constant with opposite bits. Suppose there are two such pairs in a genuine prefix, with disjoint spans, and the entire span from first to last index has width <H (last minus first). Then every completion by increasing odd integers has an odd half-gap right-edge driver at a depth t satisfying
```
k <= v2(t+1) < ell.
```
In particular its depth is at least 2^k−1. No assumption on gaps in the continuation is needed.

## Carry proof

For any completion ending at index n, let d_j denote the depth-j right-edge parity of the normalized odd-point row. The reversed Pascal identity gives a_i=Σ_j d_j binom(n−i,j) mod 2. At most one of the two disjoint pair spans crosses a boundary between successive blocks of length H in the reversed coordinate n−i. Use the other pair. In each of its two L-runs choose the unique i for which n−i is zero mod L.

These two reversed coordinates have identical bits at positions ≥ell and have all bits zero at positions <k. Their observed bits a_i are opposite. Thus some d_j=1 has opposite binomial evaluations at the two sites. By Lucas, the low k digits of j must all vanish, since a nonzero low digit would force both evaluations to zero. At least one digit of j between k and ell−1 must be one, or the evaluations would agree by their identical high digits. Hence k≤v2(j)<ell. Taking one absolute difference to go from the normalized odd-point row to the half-gap row changes j to depth j−1, and does not change the parity statement.

For any fixed lower cutoff T choose k with 2^k−1≥T. Shiu gives arbitrarily late constant runs of either bit of length 2^k. Choose four ordered runs in alternating classes, split them into two pairs, and take ell with the span width <2^ell. Start the next witness at k=ell. Every witness forces an odd entry in a disjoint valuation band. After K repetitions one obtains a finite genuine prefix forcing K distinct odd drivers beyond T on every continuation. This proves qualitative divergence without density or compactness, and yields named witnesses even if a proposed completion tries to put its entire mass in other valuation bands. It does not give growth fast enough to bound actual prime gaps.

## Two small explicit witnesses

Numbers in the middle columns are inclusive index intervals in the odd-prime list, starting with index 0 at prime 3. Each row has constant bits 1,0,1,0 or 0,1,0,1 across its four intervals.

| k, ell | First pair | Second pair | Last prime used |
|---|---|---|---:|
| 0, 2 | [7,7], [8,8] | [9,9], [10,10] | 37 |
| 2, 4 | [61011,61014], [61015,61018] | [61019,61022], [61023,61026] | 760,619 |

Thus the second prefix pins one odd driver with v2(t+1) in {0,1} and a different one in {2,3}. These tiny mass counts are not a competitor to the larger aligned-prefix budgets; it is the named valuation disjointness that is new.

```js
const N=760619, composite=new Uint8Array(N+1), primes=[];
for(let p=2;p*p<=N;p++)if(!composite[p])
 for(let j=p*p;j<=N;j+=p)composite[j]=1;
for(let p=3;p<=N;p+=2)if(!composite[p])primes.push(p);
const cases=[
 [0,2,[7,8,9,10],37],
 [2,4,[61011,61015,61019,61023],760619],
];
for(const [k,l,A,p] of cases){
 const L=2**k,H=2**l;
 if(A.some((s,i)=>i&&s<A[i-1]+L)||A[3]+L-1-A[0]>=H||
    primes[A[3]+L-1]!==p)throw Error("span");
 const bit=i=>(primes[i]>>1)&1;
 for(const [j,s] of A.entries())for(let h=0;h<L;h++)
   if(bit(s+h)!==(bit(A[0])^(j&1)))throw Error("run");
 // Check the alignment step for every possible endpoint residue.
 for(let n=0;n<H;n++){
   const block=i=>Math.floor((n-i)/H);
   const same=A[0]>=0&&(block(A[0])===block(A[1]+L-1)||
                       block(A[2])===block(A[3]+L-1));
   if(!same)throw Error("carry");
 }
}
```
This is a parity certificate at actual prime prefixes, not a proof of the leading-one conjecture. The missing comparison remains the growth of the certified tail against the new gap and the remaining hot drivers.
