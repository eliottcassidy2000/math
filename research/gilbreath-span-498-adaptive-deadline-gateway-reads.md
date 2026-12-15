# Adaptive observation at the five-round gateway deadline

The [fixed-bank deadline result](https://github.com/eliottcassidy2000/math/blob/f7efa374110c17c98a6726b4d1f93e87b3b079b6/research/weil_gilbreath_span_498_minimum_gateway_menu_and_reads.md) needs four residue reads without a known hole and three with the hole. Allowing the next read to depend on previous answers does **not** improve either worst-case number. It does improve the mean even relative to a fixed-order strategy that stops as soon as the answers certify some gateway.

Use the same published seed, 432 new-side destinations and 90 possible gateways. A gateway is usable if its shortest arrival from the seed and subsequent pair distance to the destination sum to at most five. Consider the uniform distribution on the 432 destinations. Reads of the given hole are not charged.

| Supplied information | Worst-case adaptive reads | Optimal adaptive total over destinations | Best common fixed order with early stopping |
|---|---:|---:|---:|
| No hole | 4 | 672 (mean 14/9) | 684 |
| Hole known | 3 | 502 (mean 251/216) | 586 |

Without the hole an optimal tree starts with residue mod 127. Its 432 destinations use 1,2,3,4 reads with counts 250,126,54,2. When the hole is given, the counts for 0,1,2,3 reads are 30,310,84,8. In that case choosing a *fixed order for each hole* already achieves the adaptive total of 502; the remaining mean gain over a single common order comes entirely from the hole-dependent choice. The 30 destinations at physical hole 308 need no residue reads.

## Decision recurrence and exact replay

A belief set B is terminal iff it lies in one gateway ball. For a nonterminal B and an allowance d≥1 the minimum total read count over its destinations is
```
C_d(B)=|B|+min_p Σ_r C_(d−1)(B∩{destination residue mod p = r}).
```
Ignore coordinates constant on B and empty fibers; at depth zero a nonterminal state is impossible. Each step pays one read for every still-possible destination. This recurrence simultaneously proves upper and lower bounds by induction, without assuming the chosen gateway is unique. There are only six nonconstant residue coordinates, so six levels suffice for the unrestricted mean. Separately enumerate all six-factorial fixed orders allowing identical early stopping. For the known hole, solve each hole fiber separately; for a common fixed order sum its costs across holes before minimizing. This is the same common-witness idea as the [minimum-loss subset-profile atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-minimum-loss-subset-profiles.md), with a deadline ball as the witness.

Replay the [triple closure](https://github.com/eliottcassidy2000/math/blob/9da898f637e9c48c726105b7de2331c3130c596f/research/gilbreath-span-498-full-triple-closure.md) through G, followed by the [deadline ball construction](https://github.com/eliottcassidy2000/math/blob/f7efa374110c17c98a6726b4d1f93e87b3b079b6/research/weil_gilbreath_span_498_minimum_gateway_menu_and_reads.md) through A. Rename the latter's destination mask F to Fnew to avoid clashing with the site mask, and omit the second declaration of pair if the whole first replay was run. For speed the graph computation can keep only old-to-new triple edges on coordinates 47,97,113, as justified by the [exhaustive bridge boundary](https://github.com/eliottcassidy2000/math/blob/06ba828b3be8440413eb4e752f755efebcd617c3/research/gilbreath-span-498-offset-302-triple-bridge-boundary.md); the restricted replay still has 154 directed old-to-new crossings and 90 gateway endpoints, and retains all pair edges on both sides. Append:

```js
const J=P.map((p,j)=>[p,j]).filter(([,j])=>q.slice(n).some(s=>s[j]!==q[n][j])); 
const group=(b,j)=>{let m=new Map();for(let i=0;i<K;i++)if(b&bit[i]){let x=j===-1?h[n+i]:q[n+i].charCodeAt(j);m.set(x,(m.get(x)??0n)|bit[i]);}return m;};
const Q=J.map(([p,j])=>[p,[...group(Fnew,j).values()]]);const ins=(b)=>A.findIndex(a=>(b&a)===b);
function opt(b,d){
 if(ins(b)>=0)return [0,0];
 if(d===0)return [Infinity,Infinity];
 const k=b.toString()+":"+d;if(cache.has(k))return cache.get(k);
 let best=[Infinity,Infinity];const size=pop(b);
 for(const [p,parts] of Q){const f=parts.map(a=>a&b).filter(Boolean);if(f.length<2)continue;let val=size;for(const u of f){val+=opt(u,d-1)[0];if(!isFinite(val))break;}if(val<best[0])best=[val,p];}
 cache.set(k,best);return best;
}
const cache=new Map(),pop=b=>{let r=0;for(;b;b&=b-1n)r++;return r;};
const parts=[...group(Fnew,-1)];let out=[];
for(let d=0;d<=4;d++)out.push([d,opt(Fnew,d),parts.map(([h,b])=>[h,pop(b),opt(b,d)])]); 

function fixed(b,L,d){if(ins(b)>=0)return 0;if(!d||!L.length)return Infinity;const [x,...y]=L;return pop(b)+x[1].reduce((a,s)=>a+(s&b?fixed(s&b,y,d-1):0),0);}
const per=L=>L.length===0?[[]]:L.flatMap((a,i)=>per(L.filter((_,j)=>j!==i)).map(s=>[a,...s]));
const ordered=per(Q);const bestFixed=(b,d)=>Math.min(...ordered.map(s=>fixed(b,s,d)));
const data=[4,6].map(d=>[d,opt(Fnew,d),bestFixed(Fnew,d),parts.map(([h,b])=>[h,opt(b,d)[0],bestFixed(b,d)]),Math.min(...ordered.map(s=>parts.reduce((a,[h,b])=>a+fixed(b,s,d),0)))]);
const tally=(b,d,lev,M)=>{const [best,p]=opt(b,d);if(!best){M[lev]=(M[lev]??0)+pop(b);return;}for(const a of Q.find(([j])=>j===p)[1])if(a&b)tally(a&b,d-1,lev+1,M);};
const T={},UU={};tally(Fnew,4,0,T);for(const [,b] of parts)tally(b,3,0,UU);
const x=[data[0][1][0],data[0][2],data[0][3].reduce((a,z)=>a+z[1],0),data[0][4]];
if(String(x)!=="672,684,502,586"||isFinite(out[3][1][0])||
 out[2][2].every(z=>isFinite(z[2][0]))||!out[3][2].every(z=>isFinite(z[2][0]))||
 String(data[1][1])!==String(data[0][1])||
 String(Object.values(T))!=="250,126,54,2"||String(Object.values(UU))!=="30,310,84,8")
 throw Error(JSON.stringify({data,T,UU}));

```

This is a finite decision problem on the residue graph. It does not identify which, if any, of the destinations come from consecutive primes.
