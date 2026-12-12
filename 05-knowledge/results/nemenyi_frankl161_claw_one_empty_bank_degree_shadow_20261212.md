# Frankl 161: even one empty inactive bank excludes the four-active claw

**Conditional branch exclusion only.** In the [split, both-vary setting of the claw exclusion](./nemenyi_frankl161_claw_two_empty_banks_shadow_exclusion_20261212.md), it suffices that **one** of the two varying tight basis families have a single inactive bank (necessarily empty). The other family may have arbitrarily many banks. This still leaves the claw with both tight families multi-bank, other graphs, and the proposed universal 161 floor untouched.

Let the one-bank family be for $y$. Its active bases contain all four co-singletons. If the $z$-family is also one-bank, the preceding proof applies. Otherwise the fixed shadow uses the layers **omitting $z$**, and we use the degree of $z$ to charge free rows on the other side.

## How many paid lifts contain $z$?

Write $h=|H_z|$, the number of projected $x$-bearing rows containing $z$. The shell gives $n-1$. In the $z$-only tight layer, the [active mask bound for a claw](./frankl161_original_lift_budget_five_active_exclusion_erdos_20261211.md) is four active packet masks, each with three witness tags. A second inactive bank repeats at least one entire three-tag packet (the full active mask) and at most one shell row can overlap this layer. It therefore gives at least 14 new rows. In the double tight layer the same source's shell-aware lower bound is $2m+1=9$ for active-mask minimum $m=4$. These are disjoint, so
\[
 h\ge (n-1)+14+9=n+22\ge 37.
\]
The $z$ degree is 80 in the original family, hence $|L_z|=80-h$.

## Bound the rows of $L$ omitting $z$

The fixed packet shadow across layers $00,10$ consists of 21+12 =33 $H$ rows with empty inactive trace. In addition there is exactly one shell row omitting $z$. So there are at most $46-h\le9$ unpaid $H$ rows omitting $z$, even if we ignore all witness-free lifts.

No $R\in L$ omitting $z$ can contain both a witness and an active edge. Otherwise $R$ contains a forced $H$ facet, and so is a tagged edge base in $P_x$; all such bases contain $z$. Likewise an $R$ containing $y$ contains at least three active vertices because it contains a $y$-basis. Now apply the previous shadow test with seven bits: four active, two witness, and the single tight bit $y$. Adjoin the 33 fixed packets to every candidate $R$ in one inactive trace, preserving that trace. The empty trace accounts for at most 16 candidates, even with all nine spare rows. For nonempty traces other than the full inactive set no shell is possible in a $z$-free layer; the full inactive trace can discard just the full seven-bit mask (the shell row missing $z$). The replay gives these capacities for assigned slack $s=0,\ldots,9$:
\[
\begin{array}{c|rrrrrrrrrr}
 &0&1&2&3&4&5&6&7&8&9\\\hline
 \text{empty}&16&16&16&16&16&16&16&16&16&16\\
 \text{proper nonempty}&0&1&2&5&6&7&10&10&11&11\\
 \text{full}&1&2&5&6&7&10&10&11&11&12
\end{array}
\]
Again the capacities are at most the zero-budget value plus $2s$. Different inactive traces spend disjoint $H$ slack. Thus
\[
 |L_{\not z}|\le 17+2(46-h)=109-2h\le35<h .
\]
It follows that $|L|<h+(80-h)=80$, contrary to 81. The rank floor was ignored on the nonempty traces, so these are valid upper capacities, not claims that the attaining shadow configurations lift.

## Replay

```js
const H=[];
for(const t of [0,64])for(let a=3;a<16;a+=2)
 if(!t||[7,11,13,15].includes(a))
  for(const w of [16,32,48])H.push(t|w|a);
if(H.length!==33)throw Error("packets");
const hs=new Set(H),pop=x=>x?1+pop(x&(x-1)):0;
const key=A=>[...new Set(A)].sort((a,b)=>a-b).join(",");
const parse=k=>k?k.split(",").map(Number):[];
const want=[[16,16,16,16,16,16,16,16,16,16],
 [0,1,2,5,6,7,10,10,11,11],[1,2,5,6,7,10,10,11,11,12]];
for(let type=0;type<3;type++){
 let base=0;const W=new Map;
 for(let b=0;b<128;b++){
  const a=b&15,w=b&48,y=b&64;
  if((type===0&&b&&pop(b)<4)||(y&&pop(a)<3)||(w&&(a&1)&&(a&14)))continue;
  const k=key(H.map(x=>x|b).filter(x=>type===0?!hs.has(x):type===1?true:x!==127));
  if(!k){base++;continue;}
  if(parse(k).length<=9)W.set(k,(W.get(k)||0)+1);
 }
 const states=new Set([""]);
 for(const k of W.keys())for(const U of [...states]){
  const v=key([...parse(U),...parse(k)]);
  if(parse(v).length<=9)states.add(v);
 }
 const ans=Array(10).fill(0);
 for(const v of states){
  const U=parse(v);let q=base;
  for(const [k,w] of W)if(parse(k).every(x=>U.includes(x)))q+=w;
  for(let j=U.length;j<=9;j++)ans[j]=Math.max(ans[j],q);
 }
 if(String(ans)!==String(want[type])||ans.some((x,i)=>x>ans[0]+2*i))
  throw Error([type,ans]);
}
```
