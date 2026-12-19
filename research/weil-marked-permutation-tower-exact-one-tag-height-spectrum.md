# One fixed leaf tag: the exact height spectrum and the two padding gaps

Consider the finite [marked mixed-radix permutation tower](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md), with the **same** symmetric tag on every leaf. In the parallel arity-list carry model, the precise possible total leaf counts (L) for each height are:

| Height | Possible leaf counts |
| --- | --- |
| 0 | every positive (L) |
| 1 | every (L\ge2) |
| 2 | (L=4) and every (L\ge6) |
| (h\ge3) | (L=2^h) and every (L\ge2^h+3) |

Thus extra tags in [the all-size realization](https://github.com/eliottcassidy2000/math/blob/21cf7fd88a98ac4e7b59056b585d78b5c12dae8c/research/marked-permutation-tower-exact-height-spectrum-and-extremizers.md) were not merely a convenience. At the two near-minimal sizes a genuinely new leaf tag is necessary if the height is to remain (h\ge3) in this class.

## Why one or two extra leaves cannot hide

Trace a step-h merge through an incoming type born at step h−1, all the way to a step-one merger. Each later merger is binary. If that first produced type has (w\ge2) leaves, then the final ancestor block has exactly (2^{h-1}w) leaves. Hence unless (w=2), one needs at least (3\cdot2^{h-1}) leaves. For (h\ge3) this exceeds (2^h+2).

When (w=2), the traced types are exactly the all-binary lists ((2)^j). For the first merger to make ((2)), there must be exactly two original singleton types. At every next step, the new copy of ((2)^j) must meet a parked original copy: there is only one possible production event for this list, from its unique suffix. To have a parked copy at the scheduled step there must be exactly one initial ((2)^j), for (1\le j<h). An extra copy would be consumed at step one, not parked. These mandatory blocks use exactly (2^h) leaves. An excess of one requires another singleton, while an excess of two requires either two more singletons or another ((2)). For (h\ge2) neither is compatible with the mandatory multiplicities. This also excludes (h=2,L=5), since (3\cdot 2^{h-1}=6>5).

To realize excess at least three, append one one-entry type whose arity equals that excess; it never meets any all-binary type. At (h=2,L=6) instead use three singleton types and one ((3)); the first step makes a second ((3)), and the second merges the pair. A single rooted block is complete at height zero, and a bank of (L\ge2) singletons completes in exactly one merger. This is a height spectrum for the specified finite centerless construction, not a claim about all automorphism towers or about cycles of centerful groups.

## Archive bridge and replay

As in [the three-phase Gilbreath wall](https://github.com/eliottcassidy2000/math/blob/eb2c5a0375f9697e655a051987034c5a8be605da/research/weil-gilbreath-three-clock-raw-cell-fault-deadline.md), a mark's location matters after counting its size. Two extra leaves are not automatically useful: they land precisely on the two already occupied carry addresses. The analogy concerns marked constraints, not an equivalence of dynamics.

~~~js
console.log((function(){
function height(data){let H=0, cur=data;for(;;){let M=new Map();for(let t of cur)M.set(t,(M.get(t)??0)+1);if(M.size===cur.length)return H;cur=[...M].map(([t,c])=>c===1?t:String(c)+(t?','+t:''));H++;}}
let data=[['',1]];
for(let l=2;l<=19;l++)for(let i=2;i<=l;i++)if(l%i===0)for(const [t,w] of data.filter(x=>x[1]===l/i))data.push([String(i)+(t?','+t:''),l]);
let count=0;
for(let L=1;L<=19;L++){let got=new Set();function f(pos,left,bag){if(!left){got.add(height(bag));count++;return;}
for(let i=pos;i<data.length&&data[i][1]<=left;i++)f(i,left-data[i][1],[...bag,data[i][0]]);}
f(0,L,[]);for(let h=0;h<=5;h++){const p=2**h,allowed=h===0||(L>=p&&!(h===2&&L===5)&&!(h>=3&&(L===p+1||L===p+2)));if(got.has(h)!==allowed)throw Error([L,h,...got]);}}
return count;
})());
~~~
