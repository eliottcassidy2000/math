# An exact matching rule for the prime-product guard budget

[Littlewood's span-sixteen board](https://github.com/eliottcassidy2000/abstract-structures/blob/372a5a2a2c6731d53ad77ecdbb4376f3e5d88907/abstract-concepts/gilbreath-guard-shortfalls-separate-at-span-sixteen.md) distinguishes minimum guard count from minimum largest prime. [Lagrange's cap-eight/nine periods](https://github.com/eliottcassidy2000/math/blob/4c6866356fb217bd8260dc4523d2f15fae975d6e/research/lagrange-gilbreath-cap-eight-nine-presaturation-minimum-crt-periods.md) show that optimizing the actual product matters before full saturation. The singleton decisions in this problem admit an exact greedy completion, even for uneven hole demands and overlaps at small primes.

A prime is multihit if at least one of its safe residue classes hits more than one hole. Enumerate every choice of a safe nonempty residue or omission for *those primes only*; they are all in the finite head. For each such choice, cap its load at each hole's required multiplicity and let D be the remaining total demand. All other allowed primes are singleton primes: a safe residue either covers one named hole or covers none. Retain all useful small singletons and the first D free tail primes. The latter have at least one possible assignment to every hole, by injectivity of the even offsets beyond the span cutoff. Give each residual hole as many identical slots as its debt. A singleton prime can be matched to any slot for a hole it can guard.

**Algorithm.** Scan the singleton primes in increasing order. Include one precisely if the enlarged bank can still be matched injectively to residual slots, using an augmenting path through earlier assignments when necessary. Stop once D primes are included. Compare the resulting products times the fixed multihit products over the enumerated branches and include the common factor 2. No optimization over subsets of singleton primes is needed.

To prove this, the matchable prime subsets are independent sets of a transversal matroid. Directly, in the union of matchings for smaller and larger independent sets, an alternating path augments the smaller by using a prime from the larger. Hence the greedy scan includes exactly the maximum matchable number by every price threshold. In particular the kth included prime is no larger than the kth prime of any competing feasible bank, for every k; therefore the product is minimal, and the selected *set* is unique for the branch. One need not assume a greedy slot assignment: an augmenting path can rearrange earlier slots. Larger tail primes cannot improve a branch because the first D free tail primes alone can fill every debt. A global minimum never retains a redundant singleton, because deleting it lowers the product. Multihits may overcover some holes; the capped residual demand accounts for that without silently moving their fixed residues.

This separates the genuinely coupled choice from the matching portion. In particular, if C multihit primes have at most A nonempty safe residue classes each, there are at most (A+1)^C branches, each solved by a finite polynomial-time matching scan. Within a branch the exact phases are the matchings of its unique optimal singleton bank that cover all debts, after identifying permutations of a hole's identical slots. This is an optimization for congruence certificates, not a prime-occurrence test.

## Complete check on span sixteen

The only multihit prime is 3 and its lone allowed mask hits offsets 2,8,14. Every product minimum includes it when each hole needs at least one guard: if not, add 3 and delete an outer-hole guard of larger prime, preserving both other holes. Let the debts before any guard be r₂,r₈,r₁₄. Use 5, then 7, for the middle hole as far as its remaining debt requires, and give the remaining units the smallest available tail primes. Thus the selected middle-head count is min(2,r₈−1), and the free-tail count is r₂+r₈+r₁₄−3−min(2,r₈−1).

With all demands two, the unique minimum modulus is 2·3·5·11·13=4290. There are exactly two phases, with the tail assignments to the two outer holes swapped. By CRT their starting residues are 1207 and 3067 modulo 4290 (direct residue check below). With the singleton 5 fixed, the cheapest distinct tail pair replaces 13 by 17 and gives 5610; using 7 instead of 5 costs at least 6006. With neither 5 nor 7 at least three tails are needed, and without 3 both outer holes alone need four tails. Redundant additional guards cannot beat 5610. Hence 5610 is the next distinct feasible period, with phases 2077 and 3517. In particular an optimal product can omit a useful small prime even when keeping it would leave the optimal cutoff unchanged.

~~~js
const check=(M)=>{
 const ans=[];
 for(let x=1;x<M;x+=2){
  const guards=[3,5,11,13,17].filter(p=>M%p===0);
  if([0,4,6,10,12,16].some(z=>guards.some(p=>(x+z)%p===0)))continue;
  if([2,8,14].every(z=>guards.filter(p=>(x+z)%p===0).length===2))ans.push(x);
 }
 return ans;
};
console.log(check(4290),check(5610));
~~~
