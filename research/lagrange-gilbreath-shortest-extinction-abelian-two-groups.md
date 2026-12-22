# Shortest single-forbidden extinction words distinguish finite abelian two-groups

The [odd-part reduction](https://github.com/eliottcassidy2000/math/blob/9559dbd1b3004d7e8d91fa296afb9f6f48ffe393/research/littlewood-gilbreath-offline-zoom-exact-odd-part-reduction.md) proves that on an abelian 2-group of order N, a single forbidden point has a shortest offline killing word of length N-1. [Hadamard's cyclic census](https://github.com/eliottcassidy2000/math/blob/a04dc98802be8a8187c0ed90b7fae1e473e322a5/research/hadamard-gilbreath-nonbinary-zoom-odd-factor-universal-carrier.md) counts shortest words for cyclic groups.

**Proved:** on every finite abelian 2-group, shortest words are in bijection with translated Hamilton listings of the group satisfying an exact stabilizer condition on each visited prefix. In an elementary abelian group all listings satisfy the condition, giving (N-1)! words, in striking contrast to the cyclic 2^(N-1-log_2 N). Exact counts distinguish all abelian groups of each order through 16.

The signed step symbols are elements of G, NOT quotient classes modulo q~-q. We count oriented symbols, even if their transition relations coincide. Translate the forbidden point to 0.

## A permutation with a moving translation stabilizer

In backward update order the killed set after j signs is H_j, H_0={0}, and

    H_j = {0} union ((H_(j-1)+q_j) intersect (H_(j-1)-q_j)).

Each step adds at most one in cardinality. To attain N-1 length, every step must increase by exactly one. This happens iff the two translated sets coincide, i.e. 2q_j is in the translation stabilizer of H_(j-1), and zero does not lie in H_(j-1)+q_j. On such a step

    H_j = {0} union (H_(j-1)+q_j).

Write s_j=q_1+...+q_j, p_j=-s_j, and V_j=H_j-s_j. Then V_j=V_(j-1) union {p_j}, and p_0=0. Exact maximal growth requires that p_j is new and

    2(p_j-p_(j-1)) in Stab(V_(j-1)).

Thus p_0,...,p_(N-1) must be a permutation of the group with the displayed condition, and conversely such a permutation defines a shortest killing word by q_j=p_(j-1)-p_j. This is an exact path criterion involving the previous visited SET, not just the most recent symbol. In exponent two the doubled steps vanish identically, so every permutation after p_0 works. In the cyclic case it reduces to the earlier ruler order calculation.

## Exact finite group census

An integer-only DP with state (visited mask,last vertex) counts all compatible permutations, summing multiplicities when states merge. Counts are:

| Invariant factors | Shortest words |
|---|---:|
| 4 | 2 |
| 2,2 | 6 |
| 8 | 16 |
| 4,2 | 208 |
| 2,2,2 | 5,040 |
| 16 | 2,048 |
| 8,2 | 374,784 |
| 4,4 | 1,259,520 |
| 4,2,2 | 314,873,856 |
| 2,2,2,2 | 1,307,674,368,000 |

These are unequal within each fixed order. There is no claim that this invariant distinguishes all larger groups; it already sees more than order and different counts than subgroup-chain enumeration alone.

Replay:
```js
function census(mods){
 let n=mods.reduce((a,b)=>a*b,1);
 let a=Array.from({length:n},(_,v)=>{let d=[];for(let m of mods){d.push(v%m);v=Math.floor(v/m)}return d});
 let enc=d=>d.reduceRight((v,x,i)=>x+mods[i]*v,0);
 let plus=(i,j)=>enc(a[i].map((v,k)=>(v+a[j][k])%mods[k]));
 let minus=(i,j)=>enc(a[i].map((v,k)=>(v-a[j][k]+mods[k])%mods[k]));
 let states=new Map([[n,1n]]);
 for(let j=1;j<n;j++){
  let next=new Map();
  for(let [id,count] of states){
   let mask=Math.floor(id/n),last=id%n;
   let stable=new Set();
   for(let g=0;g<n;g++){
    let x=0;
    for(let i=0;i<n;i++)if(mask>>i&1)x|=1<<plus(i,g);
    if(x===mask)stable.add(g);
   }
   for(let p=0;p<n;p++)if(!(mask>>p&1)){
    let d=minus(p,last);
    if(stable.has(plus(d,d))){
     let to=(mask|1<<p)*n+p;
     next.set(to,(next.get(to)??0n)+count)
    }
   }
  }
  states=next
 }
 return [...states.values()].reduce((a,b)=>a+b,0n)
}
for(let m of [[4],[2,2],[8],[4,2],[2,2,2],[16],[8,2],[4,4],[4,2,2],[2,2,2,2]])
 console.log(m,census(m).toString());
```
This code uses 32-bit masks only for the listed N<=16 cases and BigInt multiplicities. The permutation theorem holds for arbitrary finite abelian 2-groups.

## Three prior structures

- [Binary Cayley prescribed lifted endpoint](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/shannon_binary_cayley_prescribed_lift_direction_budget_20261211.md) distinguishes a quotient Hamilton path from its direction marks. Here we recover the entire signed step word from a *marked* Hamilton listing and add a changing stabilizer restraint.
- [Multiple forbidden theta targets](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/research/hadamard-theta-residue-multiple-forbidden-subset-sums.md) reads exact translation stabilizers at equality in a subset-sum growth bound. In the present intersection update maximal growth imposes the opposite condition: the doubled shift must lie IN the stabilizer.
- [Rule 30 trit screw lattice](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/fermat_rule30_trit_screw_stabilizer_reciprocity_20261211.md) retains a full translation group rather than only period size. Here the stabilizer is recomputed from the visited set, so its group of elements, rather than merely its cardinality, determines the next admissible directions.

This is an abstract group signed-walk result extending the fixed cyclic carrier. It is not a lifting construction for noncyclic prime-gap tapes, the unrestricted raw pair optimum, or any prime adjacency theorem.
