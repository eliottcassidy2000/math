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

## Full census in the maximal-height band

For (h\ge2) and (2^h\le L<2^{h+1}), every height-(h) multiset is one of exactly two families. Its unique step-(h) merger (there cannot be two disjoint allocations of at least (2^h) leaves) traces back to a first type of size (m=2) or 3. Such a type can be produced only by (m) singleton leaves. Its compulsory parked types are ((m),(2,m),\ldots,(2^{h-2},m)), where the final notation means (h-2) leading twos, not one arity equal to a power of two. There must be exactly one original copy of each, and the initial singleton multiplicity must be exactly (m). Conversely those conditions alone ensure an (h)-step carry, irrespective of the remaining types: the specified arrival at each parked type is its unique possible production event, and the leaf bound rules out a subsequent step. Padding may use all other arity types, with arbitrary multiplicities within the leaf budget. Unlike in the binary family, a parked block of arity 2 is harmless in the ternary family.

Let (P_{m,h}(z)=\prod_t(1-z^{|t|})^{-1}) over arity types other than the empty list and those compulsory parked types. Then the exact number at ((L,h)) in this whole band is

    [z^(L−2^h)] P_(2,h)(z) + [z^(L−3·2^(h−1))] P_(3,h)(z).
The negative exponent coefficient is zero. The two terms cannot double-count a multiset, since they specify different initial singleton multiplicities. This extends [the binary-family Euler product below the ternary threshold](https://github.com/eliottcassidy2000/math/blob/75228ab2d0fa048207cc09d9dcc746c738a99ab9/research/marked-permutation-tower-one-tag-padding-gaps.md) to the entire band.

## Archive bridge and replay

As in [the three-phase Gilbreath wall](https://github.com/eliottcassidy2000/math/blob/eb2c5a0375f9697e655a051987034c5a8be605da/research/weil-gilbreath-three-clock-raw-cell-fault-deadline.md), a mark's location matters after counting its size. Two extra leaves are not automatically useful: they land precisely on the two already occupied carry addresses. The analogy concerns marked constraints, not an equivalence of dynamics.

~~~js
console.log((function(){
function height(data){let H=0, cur=data;for(;;){let M=new Map();for(let t of cur)M.set(t,(M.get(t)??0)+1);if(M.size===cur.length)return H;cur=[...M].map(([t,c])=>c===1?t:String(c)+(t?','+t:''));H++;}}
let data=[['',1]];
for(let l=2;l<=19;l++)for(let i=2;i<=l;i++)if(l%i===0)for(const [t,w] of data.filter(x=>x[1]===l/i))data.push([String(i)+(t?','+t:''),l]);
let count=0;
for(let L=1;L<=19;L++){let got=new Set(),hist=new Map();function f(pos,left,bag){if(!left){const x=height(bag);got.add(x);hist.set(x,(hist.get(x)??0)+1);count++;return;}
for(let i=pos;i<data.length&&data[i][1]<=left;i++)f(i,left-data[i][1],[...bag,data[i][0]]);}
f(0,L,[]);for(let h=2;h<=5;h++)if(2**h<=L&&L<2**(h+1)){let coeff=(m)=>{const rem=L-m*2**(h-1);if(rem<0)return 0;let f=Array(rem+1).fill(0);f[0]=1;let bad=new Set(['']);for(let j=0;j<h-1;j++)bad.add([...Array(j).fill('2'),String(m)].join(','));for(const [t,w] of data)if(!bad.has(t))for(let i=w;i<=rem;i++)f[i]+=f[i-w];return f[rem];};if((hist.get(h)??0)!==coeff(2)+coeff(3))throw Error([h,L,hist.get(h),coeff(2),coeff(3)]);}
for(let h=0;h<=5;h++){const p=2**h,allowed=h===0||(L>=p&&!(h===2&&L===5)&&!(h>=3&&(L===p+1||L===p+2)));if(got.has(h)!==allowed)throw Error([L,h,...got]);}}
return count;
})());
~~~
