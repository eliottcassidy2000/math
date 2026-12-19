# Which new omissions pay for anchored guard exchanges?

Fix an actual consecutive odd-prime block and append one or more consecutive primes. An anchored guard is an odd prime divisor of an omitted value, with the actual prime start as the modulus residue; it cannot divide any required value. The cost is twice the product of selected guard primes. See the [cold-append definition and first examples](https://github.com/eliottcassidy2000/math/blob/654ba9a25b4558ad129a00fcf5b2d70456dc4fcf/research/gilbreath-cold-append-anchored-guards-can-leave-and-return.md).

## Component law

Write the old and new unique minimum odd guard sets as C∪O and C∪I, with C common, O outgoing, and I incoming. On O∪I draw a bipartite edge q–p when an old omitted value not covered by C is divisible by both q∈O and p∈I. Keep isolated vertices.

For each connected component K:

1. Replacing the outgoing guards of K by its incoming guards preserves coverage of the old block. Conversely, restoring the outgoing guards of K and dropping its incoming guards preserves coverage of the old block. Indeed every old omission not covered by C has at least one guard on each shore, and all of its guards in O∪I lie in the same component.
2. The product of incoming guards in K is strictly greater than the product of its outgoing guards (empty product one). Otherwise the first replacement would improve or tie the old minimum; distinct sets have distinct products. Incoming guards are legal on the old block. Likewise restoring old guards cannot hit a newly appended prime, since every old guard divided a smaller old omission.
3. There is a newly omitted value whose new-optimum guards all lie in I∩K and which is not divisible by any restored guard in O∩K. Otherwise the reverse replacement preserves coverage of the new block and strictly reduces cost, contradicting new optimality.

Thus exchange components inject into newly omitted values not covered by C. In particular, with only one such omission all changes are connected through old omissions. Every outgoing guard has an incoming neighbor (also follows from old minimality), and neighboring primes have product at most the old endpoint. A forced change can propagate across old omissions even if the changed guard never appears at the new sites.

## Exact lock penalty: 253 on a single cold append

Take actual consecutive primes starting at 87,643 and ending at 87,721, then append 87,739. The half-gaps are (3,11,4,2,4,3,2,9,1,9). The leading heights are (3,8,1,4,1,3,1,0,0,0): the positive-depth first hit remains at 1 and the new apex is 0.

The common guards are {3,5,7,29,43,73,139,229,239}. Old optimum adds {11,23}; new optimum adds {13,37,59}. The entire exchange graph is:
- 23–37 via 87,653. New omission 87,727 funds this component.
- 11–13 via 87,659. New omission 87,737 funds this component.
- Isolated 59, funded by new omission 87,733.

The old minimum is 36,794,026,181,721,270; the new minimum is 4,127,184,462,494,339,610. Requiring every old guard to remain costs 1,044,177,669,011,067,921,330. The ratio is exactly 11·23=253. This attains the general upper bound: the union of both sets is a legal locked cover whose product is the new minimum times the product of the outgoing primes. The bound is pointwise; no claim of a global largest ratio.

## Replay (plain JavaScript)

At each step, select an uncovered omission and branch on its possible guards. The inherited set is passed as the seed only on the locked run. Factoring every intervening odd number certifies exactly which sites are omitted. The check concerns an actual prime block, not a claim about the leading-one wall.

```js
function factors(n) {
  const out=[];
  for(let p=2;p*p<=n;p++) if(n%p===0){
    out.push(p);
    do {n/=p} while(n%p===0);
  }
  if(n>1)out.push(n);
  return out;
}
function audit(a,b,seed=[]){
  const ps=[], requirements=[];
  for(let x=a;x<=b;x+=2){
    const f=factors(x);
    if(f.length===1&&f[0]===x)ps.push(x);
    else requirements.push(f);
  }
  if(ps[0]!==a||ps.at(-1)!==b)throw Error("bad endpoint");
  const pinned=new Set(ps);
  for(let i=0;i<requirements.length;i++){
    requirements[i]=requirements[i].filter(p=>!pinned.has(p));
  }
  let best=null, guards=[];
  function visit(g,m){
    if(best!==null&&m>=best)return;
    const missed=requirements.find(f=>!f.some(p=>g.includes(p)));
    if(!missed){best=m; guards=[...g].sort((x,y)=>x-y);return;}
    for(const p of missed)visit([...g,p],m*BigInt(p));
  }
  visit(seed,seed.reduce((v,p)=>v*BigInt(p),2n));
  let w=ps.slice(1).map((p,i)=>(p-ps[i])/2), heights=[];
  while(w.length){heights.push(w[0]);w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}
  return [String(best),guards,heights.findIndex((x,i)=>i>0&&x>1),heights.at(-1)];
}
const old=audit(87643,87721), next=audit(87643,87739), lock=audit(87643,87739,old[1]);
if(old[0]!=="36794026181721270"||next[0]!=="4127184462494339610"||lock[0]!=="1044177669011067921330"||BigInt(lock[0])!==253n*BigInt(next[0])||old[2]!==1||next[2]!==1||next[3]!==0)throw Error(JSON.stringify({old,next,lock}));
```
