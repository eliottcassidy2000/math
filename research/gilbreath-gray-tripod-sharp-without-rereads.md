# An optimal Gray tripod repair bank without rereads

Sources: [external endpoints on a known arc](https://github.com/eliottcassidy2000/abstract-structures/blob/fd99175b2d2ec0e62b9183c7ab92443919ec2a18/abstract-concepts/external-endpoint-on-a-known-gray-arc.md), [two deleted Gray edges as side marks](https://github.com/eliottcassidy2000/math/blob/5870aadd01d35e83f53f923041f371fe700d785c/research/gilbreath-aligned-gray-deletions-exact-chain-repair_20261215.md), and the [aligned cubic panel](https://github.com/eliottcassidy2000/math/blob/27f75d622e4fbffefc2dcf7a273fccd6dc6167cc/research/gilbreath-aligned-cubic-first-panel-gray-tripods.md).

A bad syndrome has named a chain of two matching a-edge tripod arms joined through their ports, with a>=1. Every first-panel comparison except the sole lie is truthful. Previous repair read a matched pair at each depth (including a repeat of the joining edge), and one deleted Gray edge to locate the arm. **Instead, omit the repeat and read the deleted Gray edge in both affected fibers**, one at each port. The budget remains exactly a+1 for all 2a+1 suspects. Every comparison in the repair bank is fresh.

Subtract the reported parity along the first-panel tree path from each deleted-edge answer. The two residuals are (1,0) for a fault in the first arm, (0,1) for a fault in the second arm, and (0,0) for a fault at the join. This works because the return from the port to a different arm uses the entire suspect arm, not the join and not the other fiber. These are actual aligned comparisons and differ from all first-panel reads by construction. The remaining a-1 repair queries compare the two matching fiber positions at distances 1,...,a-1 **from the port**. They read across distinct fresh cross-fiber edges. Their first-panel path residuals are the threshold bits [d<=j] at j=1,...,a-1 for an arm fault d edges from the join (number d=1 means nearest the port). They distinguish all a depths on the arm already identified. For a=1 only the two deleted-edge comparisons are needed. A clean syndrome with a connected bridgeless first panel has no alternatives up to global complement.

The prior interval-signature lower bound on the full 2a+1 chain forces at least a+1 even with unrestricted comparisons. Thus removing the repeated edge does not change the optimum. This applies to the previous aligned tripod panel at 512 sites (532 distinct reads worst case) and to its two-fiber theta specialization whenever both arms have the stated deleted-edge port property. It does not reach the unrestricted 531 first-panel benchmark at 512, and says nothing about whether the actual primes exhibit a fault.

Direct signature replay, a=1,...,128, separates all 16,640 hypotheses:
```js
for(let a=1;a<=128;a++){
  const seen=new Set();
  for(let t=-a;t<=a;t++) seen.add([
    +(t<0),+(t>0),...Array.from({length:a-1},(_,i)=>+(Math.abs(t)<=i+1))
  ].join(""));
  if(seen.size!==2*a+1) throw Error(a);
}
```
