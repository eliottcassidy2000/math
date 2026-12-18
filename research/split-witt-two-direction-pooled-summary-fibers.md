# Exact fibers and named recovery of pooled contact switches

[Shannon's two-direction deficit](https://github.com/eliottcassidy2000/abstract-structures/blob/028cb67211be2d20d80b5a6172f2849126396125/abstract-concepts/witt-affine-coset-sector-two-direction-deficit.md) counts the deterministic summary sector. Here the observation is stronger: for each summary value we know **how many physical parents chose each direction**. These exact totals still leave large, computable fibers.

Fix a linear Hamming shore of n=2^m coordinates labelled by F₂^m. Declare an affine menu of dimension r≥1, with L=n/2^r coordinate cosets, but use just a fixed pair of directions a,b from that menu. Let φ be the map taking a word to its parity and inner label XOR in every coset. Let w=a+b. The physical switch components are cosets of the subspace J_w of even unions of w-coordinate pairs. A legal board chooses independently whether to switch all parents in each such component. See the [named two-direction switch theorem](https://github.com/eliottcassidy2000/math/blob/7666e47414e41f82b86c735db06467a62d8a4397/research/split-witt-saturated-contact-direction-minimum-distance.md).

## The exact summary fiber

The components fall into
```
g = 2^(rL−m) groups of h = 2^(n/2−rL) components each.
```
Groups correspond to cosets of φ(J_w) in φ(H), where H is the full even shore. In every raw summary cell belonging to group i, the reported number of switched parents is
```
2^(n/2−L) t_i,
```
where t_i is the number of switched components among that group's h components. Thus the vector of all exact raw-summary counts is equivalent to the list (t_i). Every t_i between zero and h is possible independently. The number of compatible named physical boards is exactly
```
prod_i binom(h,t_i).
```
Deterministic summary-based switches are precisely the extreme t_i∈{0,h} cases, recovering the previously counted 2^g boards. Exact aggregate loads, unlike deterministic summary-based routing, also include all intermediate values.

To prove the grouping, the coordinate labels in each U-coset split into w-pairs. One such pair contributes zero parity and an inner XOR w on its coordinate coset. An even number of pairs therefore maps to any even-parity pattern of w-entries across the L cosets, and every such pattern can be produced. This is φ(J_w) of dimension L−1. The total summary image has dimension (L−1−(m−r))+r(L−1): the parity profile is an even vector of zero label sum in the quotient and the inner XORs have one aggregate relation. Quotienting by φ(J_w) leaves dimension rL−m. Each physical component J_w has size 2^(n/2−1), so its preimage over any summary point in its image has size 2^(n/2−L). This gives both the multiplicity per cell and the number h of components per group.

For n=16, r=3, a cell-count vector giving t_i=2 in all four groups leaves exactly 6^4=1,296 distinct named opposite shores. There are 128 switched parents in each of the eight raw summary cells, despite those many distinct boards.

## Recovering the boards with individual named queries

Querying the direction at a named physical parent is exactly a query to that component's bit. A group with t_i in {0,h} needs no queries. Any mixed group needs h−1 reads in the worst case, even with feedback. The upper bound just reads all but one bit. For the lower bound, keep at least one unread bit of each type until two are left: so long as more than two remain, one of the two remaining quotas is at least two and can be used to answer the next new query. Separate groups realize this adversary independently, even when the reader interleaves them.

Under the uniform distribution on the boards in the fiber, the optimal expected query count for one group, including extremes, is
```
h − t_i/(h−t_i+1) − (h−t_i)/(t_i+1).
```
No adaptive order changes the law of the next new bit within a group (the unread positions are exchangeable). Stop as soon as either quota is exhausted. The expected unqueried trailing run of ones is t_i/(h−t_i+1), because a uniform word distributes its ones into the gaps between zeros as an exchangeable composition. The trailing-zero term follows by symmetry. For four balanced groups of size four, this gives **12 worst case and 32/3 on average**, versus 0 queries for a deterministic summary-based board with its aggregate report known.

## Physical replay at n=16

```js
const n=16, odd=x=>{let t=0;for(;x;x&=x-1)t^=1;return t;};
const val=(x,lo,hi)=>{let t=0;for(let i=lo;i<hi;i++)if((x>>i)&1)t^=i&7;return t;};
const H=Array.from({length:1<<n},(_,x)=>x).filter(x=>!odd(x)&&!odd(x>>8)&&val(x,0,8)===val(x,8,16));
const J=H.filter(x=>{for(let i=0;i<n;i++)if((x>>i&1)!==(x>>(i^1)&1))return false;return true;});
const seen=new Set(), groups=Array.from({length:4},()=>[]);
for(const x of H){if(seen.has(x))continue;
 const C=J.map(y=>x^y); C.forEach(z=>seen.add(z));
 const raw=Array(8).fill(0);C.forEach(z=>raw[val(z,8,16)]++);
 const group=val(x,8,16)>>1;
 if(raw.some((v,k)=>v!==(k>>1===group?64:0)))throw Error(raw);
 groups[group].push(C);
}
if(H.length!==2048||J.length!==128||groups.some(G=>G.length!==4))throw Error(groups.map(G=>G.length));

```

This is a local named two-direction comparison, not a claim that larger menus or arithmetic frames have the same observer budgets.
