# Four fixed gap slots are necessary and sufficient against one erasure

In the width-13 Gilbreath four-gram model, the report gives both pinned four-gap ends and the directed four-gram multiset. Inspect named physical gaps at most once each; the inspection is one bit, with the threshold chosen from the report. An erasure reports no value. **Exactly four fixed slots are necessary and sufficient to tolerate one erasure, and the unique minimum bank is {5,7,8,9}.** Two record-chosen slots suffice when the addresses are not fixed. Two erasures are impossible even with all slots.

Use the [36 exact first-hit templates](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md). Their positional disagreement supports (one-based) are
`{8,9}, {7,8,9}, {7,9}, {6,7,8,9}, {5,6,7,8,9}, {5,9}`.
Consequently each support intersects the bank in at least two places. Whenever the depth is ambiguous there are only two viable words; at a disagreeing slot, set the threshold to the smaller value and test strict greater-than. The test can be omitted at any known constant slot, or replaced with a constant bit. Any clean disagreeing bit determines the correct depth.

For necessity, here are common-wheel witnesses with disagreement support exactly {5,9}, {7,9}, and {8,9}. Each must contribute at least two named slots, since a single separating read could be erased. Their union is exactly the stated bank. Using both erasures to erase the two differing slots of any witness gives impossibility even for record-dependent address order. These are wheel witnesses, not demonstrated prime windows.

```js
// K is the template array from the linked replay, obtained by ending it with
// return [...keep.values()];
function check(K){
 const sup=(a,b)=>a.flatMap((x,i)=>x!==b[i]?[i+1]:[]);
 const bank=[5,7,8,9];
 for(const [a,b] of K)if(sup(a,b).filter(x=>bank.includes(x)).length<2)throw Error("upper");
 const W={"8,9":[[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40],13,12,266],"7,9":[[1,2,4,8,10,8,10,8,79,8,10,8,1],[1,2,4,8,10,8,79,8,10,8,10,8,1],8,6,314],"5,9":[[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1],6,4,242]};
 const hist=w=>[w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join()).sort()].join("|");
 function depth(w){for(let d=0;w.length;d++){if(w[0]!==1)return d;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return 13;}
 const off=w=>w.reduce((a,x)=>[...a,a.at(-1)+2*x],[0]);
 for(const [s,[a,b,d,e]] of Object.entries(W)){
  if(sup(a,b).join()!==s||hist(a)!==hist(b)||depth(a)!==d||depth(b)!==e||d===e)throw Error("witness");
  const U=[...new Set([...off(a),...off(b)])];if(U.length>=29)throw Error("size");
  for(const p of [2,3,5,7,11,13,17,19,23])if(new Set(U.map(x=>x%p)).size===p)throw Error("wheel");
 }
}
```
