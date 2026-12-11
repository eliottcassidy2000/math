# Three-check physical reports: the majority triangle gives the exact budget

**Proved for separated binary reports.** Extend the [two-check formula](https://github.com/eliottcassidy2000/math/commit/e07eb404f4aea8cb171814f367d3e5078ddd0c7c) to a physical contact space C=ker H for **three** binary parity checks. Here a report on contacts x,y∈C reveals exactly the palettes in the support of x+y; reports may repeat. The budget for minimum report distance d≥1 is still

    ceil(Kd/(K−1)),

but K now depends on a majority-parity triangle, not just the sizes of complementary pairs. The same proof gives the exact maximum packing for *heterogeneous* palette capacities.

## Formula and the new parity mark

Write h=H·1, the syndrome of the all-ones vector. If h=0, C contains the full report and the minimum is d. Otherwise quotient F₂³ by the line of h. Its three nonzero classes have lifts (u_i,u_i+h), i=1,2,3; choose the base lifts so u_1+u_2+u_3=0. Let n_(i,0),n_(i,1) be their palette counts and n_h count columns equal to h. Define

    P = sum_i min(n_(i,0),n_(i,1)),
    M = min_i |n_(i,0)−n_(i,1)|,
    b_i = bit of the more numerous lift in class i,
    K = n_h + P + M · indicator(b_1 XOR b_2 XOR b_3 = 1).

Ties can be broken arbitrarily since then M=0. This parity mark is independent of a change of linear section: an even number of lifts get swapped. When K=1, positive distance is impossible. K≥1 because the full index set itself has syndrome h, so there is an inclusion-minimal omission set. Zero-syndrome columns do not enter K.

## Pack the omissions, then recover the report budget

The set of omitted palettes in any report has syndrome h, since its complement is a codeword. Shrinking an omission to an inclusion-minimal syndrome-h set can only improve all singleton distances. Conversely every such omission gives a physical report by taking contacts 0 and the indicator of its complement. As in the separated-report model, the minimum distance over nonempty changed sets equals the least number of reports containing a singleton palette: any report touching a changed palette changes its output.

An inclusion-minimal set summing to h has independent columns: a nonempty zero-sum subset could otherwise be removed. Hence it has at most three columns. The possibilities are a singleton h, a complementary pair in one quotient class, or one lift from each of the three nonzero quotient classes. The triple is valid exactly when its three lift bits sum to 1. Repeated zero columns or a column h inside a pair or triple cannot belong to a minimal set. Conversely each of the listed types is minimal.

Give each actual palette a possibly different nonnegative integer omission capacity and aggregate capacities into seven totals for these types. The expression for K, using the aggregated capacities in place of the counts, is **exactly** the largest number of minimal omissions that can be packed, where a palette may occur as many times as its capacity. Here is the upper bound. In any packing, take two triples with different bit patterns. Their odd-parity patterns differ in exactly two quotient classes. Replace the two triples by one complementary pair in each of those two classes; this preserves the number of omissions and uses no extra capacity. Iterate until all remaining triples have one common bit pattern, with T copies. The singleton h contributes at most its own capacity. In each quotient class the number of complementary pairs is at most its original pair capacity minus

    max(0,T−s_i), where s_i = capacity of chosen lift − capacity of opposite lift.

Indeed a triple uses one chosen lift and cannot use the other. If any chosen lift is a minority or tied, that class alone loses at least T pairs, so triples give no gain over the original pair sum. Otherwise all chosen lifts are the majority pattern. If it has odd parity, the gain is at most `T−max(0,T−min_i s_i)≤min_i s_i=M`; if it has even parity this pattern is forbidden. For the matching lower bound, take all singletons and maximal complementary pairs, then fill the majority leftovers by M triples exactly when their pattern has odd parity. Assignment to actual palettes from the type capacities is possible since each omission uses each of its prescribed types at most once.

For m reports with distance d each palette may be omitted at most m−d times. The exact packing count is therefore (m−d)K, by homogeneity. Any subfamily of a packing is also a packing, so the necessary and sufficient inequality is `m≤(m−d)K`. If the all-omitted set represents a zero report, it is irrelevant: for K>1 a minimal all-omitted set cannot coexist with another disjoint minimal omission (K is the capacity-one optimum). For K=1 no finite bank gives positive distance; equivalently some palette is uncovered by every legal report, since a finite union of legal supports would otherwise cover all palettes. This remains a fixed-report result with repeats, not an adaptive grouped-lie assertion.

## Equal sizes, different costs

With no h-columns and lift counts (3,1),(3,1),(3,1), the actual sum of all columns is h, and K=3. Flip the heavier lift only in the first class, to (1,3),(3,1),(3,1). The sum is still h, all three pair capacities and class totals are unchanged, but K=5. At distance four the first support needs six reports and the second only five. A triplet of majorities remembers a sign relation that the three complementary pair totals cannot see.

## Replay

Check all 16,384 seven-type capacity vectors with entries 0,1,2,3 by recursive integer packing. This includes 2,048 count vectors whose total syndrome is exactly the marked h.

```js
// Index 0 is h; index 1+2i+b is lift b of nonzero quotient class i.
const edges=[[0],[1,2],[3,4],[5,6]];
for(let b=0;b<8;b++)if([b&1,(b>>1)&1,(b>>2)&1].reduce((a,z)=>a^z,0))
 edges.push([1+(b&1),3+((b>>1)&1),5+((b>>2)&1)]);
const memo=new Map();
function brute(x){
 const key=x.join(",");if(memo.has(key))return memo.get(key);
 let best=0;
 for(const S of edges)if(S.every(i=>x[i]>0)){
  const y=x.slice();for(const i of S)y[i]--;
  best=Math.max(best,1+brute(y));
 }
 memo.set(key,best);return best;
}
function formula(x){
 let p=0,b=0,M=Infinity;
 for(let i=1;i<7;i+=2){p+=Math.min(x[i],x[i+1]);b^=+(x[i+1]>x[i]);M=Math.min(M,Math.abs(x[i]-x[i+1]))}
 return x[0]+p+b*M;
}
let checks=0,actualSyndrome=0;
for(let k=0;k<4**7;k++){
 const x=Array.from({length:7},(_,i)=>(k>>(2*i))&3);
 if(brute(x)!==formula(x))throw Error(x);
 checks++;
 const syndrome=x.reduce((s,n,i)=>s^((n&1)?[1,2,3,4,5,6,7][i]:0),0);
 if(syndrome===1)actualSyndrome++;
}
console.log({checks,actualSyndrome,example:[formula([0,3,1,3,1,3,1]),formula([0,1,3,3,1,3,1])]});
```
