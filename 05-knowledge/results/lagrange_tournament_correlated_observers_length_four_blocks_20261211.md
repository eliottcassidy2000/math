# Correlated first-moment observers reach 30% for transitive blocks through size four

**Result.** Let the known even tournament parent, after switching, have signed-twin components that are transitive blocks of sizes at most four, with uniform arcs between blocks and no signed twins between blocks. Then for every fixed θ<3/10 a fixed bank of O_θ(n/log n) distinct physical sign observers recovers every binary attachment from wᵀAv against up to θ of its scalar replies corrupted. This extends the [paired observer theorem for a matching of twins](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_tournament_paired_observers_fault_fraction_three_tenths_20261211.md) to twin paths of length two and three in that block model. It does not cover a spanning transitive block or claim a better universal error radius.

## A block law with one algebraically forbidden exception

On four signs, give each of ++++ and ---- probability 1/10, and give each of the eight odd-parity patterns probability 1/10. Use its exchangeable marginals on smaller blocks and use independent blocks. Equivalently, choose common signs with probability 1/5 or a uniform odd-parity word with probability 4/5. The two-site marginal has agreement 3/5. The three-site marginal gives each common pattern probability 1/5 and the six others probability 1/10. Switching back still yields physical sign columns.

Write z=Ad for a ternary attachment difference d. In a block with three nonzero coefficients, any fixed scalar sum selects an antichain of sign patterns after switching coefficient signs to positive. An antichain in dimension three has at most three elements. If it includes both common patterns before the coefficient switch, the target sum must be zero, in which case the two form the only complementary pair and no other zero pattern exists: for three nonzero coefficients, a zero requires one magnitude to equal the sum of the other two. Otherwise at most one mass-1/5 pattern occurs with the other weights at most 1/10. Thus the maximum atom is 2/5.

For a full four-coefficient block let T be the sum of the coefficients. The contribution has atoms ±T and ±(T−2z_i), each initially of weight 1/10 before combining coincidences. At a nonzero value at most one sign for each index contributes. If the value is ±T, at most three indices can contribute because their coefficients would have to equal T (none is zero), so the total is still at most 2/5. At zero, if T=0 the only contributions are the common patterns. Otherwise only indices with z_i=T/2 contribute. The sole exceptional pattern is a permutation of (a,a,a,−a), a≠0. Its zero mass is 3/5, but each nonzero atom has mass only 1/10. Convolving it with any other nonempty block brings the maximum down to at most (3/5)·(3/5)+(1/10)·(2/5)=2/5, since every block has maximal atom ≤3/5.

An **isolated** exceptional block is not an actual image Ad. As n is even, A mod 2=I+J is its own inverse, and z has even coordinate sum in the exceptional pattern. If a is even then d is identically zero; otherwise d is supported exactly on the four block sites, with ±1 there. Any outside row sees the block uniformly, so sum d_i=0. In transitive order within the block, sum z_i=(−3,−1,1,3)·d is therefore a multiple of four. But for three copies of a and one of −a this sum is 2a, not a multiple of four. The use of an outside row is why we require proper blocks (automatic here for n>4).

## Finish the cases with pair and singleton support

When all active blocks have support at most two, use the two-site marginal of the previous matching result. A complete active pair contributes u/2 at each of ±(a+b) and (1−u)/2 at each of ±(a−b), u=3/5. Unless a=−b≠0 its largest atom is ≤2/5. Such an opposite pair is heavy, with zero atom 3/5 and each of two nonzero atoms 1/5.

* A fair singleton plus any active pair gives maximal atom at most (3/5+1/5)/2=2/5. Singletons alone with support ≥3 have the fair antichain bound ≤3/8. With two singletons, equal magnitudes would force cross-block signed twins: since the sum of z is even, mod 2 puts d on precisely those two sites (if the common magnitude were even, d=0), and the outside zero rows give the signed twin relation. With one singleton, zero is impossible.
* A single heavy pair is impossible as the entire support: mod 2 again puts d on those two sites and their opposite image entries force a negative twin relation. An outside row sees the two members of a proper switched transitive block identically, not negatively.
* For exactly two heavy pairs in different blocks with no other support, mod 2 puts d on one or both pairs. If only one is present, the other has equal output entries by the uniform interblock arcs, a contradiction. If both are present, the first pair's zero sum requires a within-pair term 0 or ±2 to cancel an interblock term 0 or ±4. Hence d's entries in the first pair must be equal and the other pair's opposite; reversing roles gives a contradiction. This works also when a support pair occupies two nonconsecutive positions inside its block: only d's supported sites enter the calculation.
* Three heavy pairs already have maximum atom ≤0.392: the first two give at most 0.44 at zero and at most 0.32 at nonzero points, and a third puts at most 0.6 of its weight on a translate of zero. Further convolution cannot increase a maximal atom.

Thus P(wᵀz=0)≤2/5 for every nonzero actual difference. This uses block-dependent signs, not a common independent-copy bias.

## Compressing the bank

For support size s, expose each active block's sign pattern up to global negation. Conditional on these patterns, the remaining independent fair block signs multiply their amplitudes. Each active block has nonzero amplitude with probability at least 2/5 from the atom bounds, and at least s/4 blocks are active. Chernoff and the fair antichain bound yield O(s^(-1/2)) scalar collision probability. For s≤√n, the O(n)-bounded integer coefficients of z give only exp(O(√n log n)) possible sparse vectors, so Chernoff controls their collision frequencies simultaneously within any fixed slack above 2/5. For larger s the probability of an individual collision is O(n^(-1/4)); a binomial union bound over the at most 3^n ternary differences rules out that same high collision frequency with M=C n/log n observers, for a sufficiently large fixed C. The maximum probability of an individual full sign row is exponentially small since there are at least n/4 independent nondegenerate blocks; repeats can be excluded. Thus the minimum report distance exceeds 2θM as claimed.

The replay checks the 4,096 local integer patterns with four nonzero coefficients of magnitudes at most four. The proof has no such coefficient cap.
```javascript
function maxMass(v){
 let m=new Map();
 for(let s=0;s<16;s++){
  let k=0,z=0;for(let i=0;i<4;i++){const b=(s>>i)&1;k+=b;z+=v[i]*(b?1:-1);}
  const w=(k===0||k===4||k%2)?1:0;
  m.set(z,(m.get(z)||0)+w);
 }
 return m;
}
let checks=0;
for(let a=-4;a<=4;a++)for(let b=-4;b<=4;b++)for(let c=-4;c<=4;c++)for(let d=-4;d<=4;d++){
 if(!a||!b||!c||!d)continue;
 const v=[a,b,c,d], m=maxMass(v), T=a+b+c+d;
 const ex=v.filter(x=>2*x===T).length===3;
 for(const [z,h] of m){
  if(h>4&&(!ex||z!==0||h!==6))throw Error([v,z,h]);
  if(ex&&z&&h>1)throw Error([v,z,h,"nonzero exception"]);
 }
 if(ex&&m.get(0)!==6)throw Error("exceptional zero");
 checks++;
}
console.log(checks);
```

## Dictionary

* The [common-bias barrier](https://github.com/eliottcassidy2000/math/commit/8da30df24783b6b81942836a6c74ebea3f653dd8) explains why independent signs alone cannot achieve this improvement. The correlated odd-parity law keeps a good two-site marginal without assigning enough mass to the usual four-sign cancellation pattern.
* [The noncrossing pair-query ear obstruction](https://github.com/eliottcassidy2000/math/commit/a04cfdf5c821faa25fe8286244e7fd6cf6e30ba7) is another case where low-dimensional supports carry the whole difficulty; here the marked support is a physical twin block rather than a disk ear.
* [The transitive spectral bank](https://github.com/eliottcassidy2000/math/commit/ece0769878b829c2ea0496eb0764afd278dc3524) runs on a spanning block but keeps entire vectors of odd moments and can tolerate a different corruption fraction. The two statements concern distinct alphabets.
