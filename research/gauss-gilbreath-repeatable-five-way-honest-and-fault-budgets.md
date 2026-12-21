# Fault-aware recovery on a product of repeatable five-way registers

Take N disjoint occurrences of [Hadamard's repeatable five-way wheel register](https://github.com/eliottcassidy2000/math/blob/05ca401fd27120ab1e950d7941a70bcd8b0c928f/research/hadamard-gilbreath-five-way-repeatable-any-finite-wheel.md) with their prescribed entering histories. Thus its 5^N choices are arbitrary Cartesian combinations. Every query is confined to one occurrence and can be used only once. There is one unflagged wrong report in the **whole** reading process.

* With only the physical memberships plus one local x XOR y report per occurrence, the worst-case optimum is exactly **5N+1**, and the optimal average on honest reports under the uniform product prior is **18N/5**.
* With exact independent interval reports internal to each occurrence, the honest uniform mean is exactly **14N/5**, and the worst-case optimum is between **3N+1 and 3N+2**. For N=1 it is 5. These bounds do not allow intervals crossing between occurrences.

[Shannon's arithmetic secant](https://github.com/eliottcassidy2000/math/blob/aa9bb465cf6d3cc246aa0cd4c1328152f41bfb24/research/shannon-gilbreath-five-way-secants-exact-fault-frontier.md) supplies the parity by one actual interval read, followed by a deterministic reduction if only the Boolean value is retained. The exact integer model uses all six interval equality partitions instead.

## Local policies

The local memoization below tracks zero- and one-mismatch masks Z,O, remaining capacities of each report type, remaining honest depth a, and remaining total depth b. For a possible matching mask M the transition is (Z∩M,(Z minus M)∪(O∩M)). Sum honest-answer lengths using the number of candidates in Z at each visited decision node. The local triples (least honest worst depth, feasible overall worst depth with that honest bound, least sum of honest lengths across the five words) are (5,6,18) for memberships plus one pair parity; (3,5,14) for integer secants. The sum minima are unrestricted by depth because all physical slots are checked as the loose bound, and the minima are also attained at the stated sharp depths.

## Product bounds

For the lower bound on honest worst depth, choose a truthful branch each time that lowers the sum of the local remaining honest decision depths by at most one. A correct global leaf must certify each local word against one lie, as a rival in just one factor is a rival for the full product. Thus some truthful transcript has length at least the sum of the local minima. One extra read is forced: if that transcript stops exactly at the sum, just before its last query another tape is still viable. The rival must have had one earlier mismatch and disagree on the last answer, or it would remain viable after the last truthful answer. Reply instead with its answer: both tapes are now feasible. This uses the convention that an optimal strategy stops as soon as it can decode.

For the upper bounds, process the occurrences consecutively with the locally optimal policies. A lie-free block stays at its honest depth, and at most one block can exceed it. Thus the total is at most 5N+1 for the parity palette and 3N+2 for the exact intervals. The parity bound matches the lower bound. For the honest average, fix all other words and simulate their truthful answers. Any global protocol then induces a local fault-correcting protocol, so its local query count averaged over the five possibilities cannot beat the local average, regardless of interleaving. Sum and average over the fixed words. The consecutive local policy attains the bound.

This is a read theorem about independently faultable reports on a wheel-fiber product, not a guarantee that the product is realized by consecutive primes.

## Exact replay

Run the following decision recursion once for each palette.
~~~js
function check(Q,C,a,b,total) {
 const P=31,pop=x=>x.toString(2).replaceAll("0","").length;
 const memo=new Map;
 function sum(z,o,c,a,b){
  let s=z|o;
  if(!(s&(s-1)))return 0;
  if(!b||(z&&!a))return Infinity;
  const k=[z,o,...c,a,b].join();
  if(memo.has(k))return memo.get(k);
  let best=Infinity;
  for(let j=0;j<c.length;j++)if(c[j]){
   let d=c.slice();d[j]--;
   let v=pop(z);
   for(const r of [...Q[j],0])v+=sum(z&r,(z&~r)|(o&r),d,Math.max(0,a-1),b-1);
   best=Math.min(best,v);
  }
  memo.set(k,best);return best;
 }
 const D=C.reduce((s,v)=>s+v,0);
 if(sum(P,0,C,a,b)!==total||sum(P,0,C,D,D)!==total||
    sum(P,0,C,a-1,D)!==Infinity||sum(P,0,C,D,b-1)!==Infinity)throw Error("local optimum");
}
const W=[0,1,2,3,4],pop=x=>x.toString(2).replaceAll("0","").length;
const masks=[1,2,4,3].map(j=>W.reduce((s,x,k)=>s|((pop(x&j)%2)<<k),0));
check(masks.map(m=>[m,31^m]),[2,2,6,1],5,6,18);
check([[3,28],[27,4],[9,18,4],[3,4,24],[17,2,4,8],[9,22]],[4,52,10,8,1,2],3,5,14);
~~~
