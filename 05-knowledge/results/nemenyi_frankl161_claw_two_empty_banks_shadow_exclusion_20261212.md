# Frankl 161: the four-active claw with two empty inactive banks is excluded

**Conditional branch exclusion only.** In the stabilized no-triple antichain case for [Long's proposed 161 threshold](https://github.com/long-mathematics/frankl-union-closed-sets/blob/244d20f886663d1b97aa9b6efa704b4b1afaa2cd/research/finite161/README.md), take a seven-edge tight coordinate $x$, three tight coordinates $x,y,z$, two split projected degree-77 witnesses $u,v$, and both $y,z$ varying on $P_x$. Suppose the exterior witness graph is the four-active claw and each of the $y$- and $z$-basis families has only one inactive trace. There is no lift with $|H|=80$, $|L|=81$. Other inactive-bank patterns in the claw, the matching and the smaller witness graphs are not covered.

The method extends [Erdős's saturation shadows for the four-active path](./frankl161_four_active_path_saturation_shadow_erdos_20261212.md). Here the packet floor leaves up to four uncharged $H$ rows. Instead of assuming exact equality, charge every allowed inactive fiber of $L$ against those same four rows.

## The already paid packet budget

Use $H,L,P_x$ and the [split, both-vary packet setting](./frankl161_original_lift_budget_five_active_exclusion_erdos_20261211.md). Let $T$ be the four active vertices (one claw center and three leaves), and $I$ the inactive exterior, $|I|=n-9$ with $n\ge15$. All $y$-bases and $z$-bases avoid both witnesses and the other tight points. A single bank must have empty inactive trace by the empty intersection of the exteriors of its bases. A basis has rank at least four and hence uses at least three active vertices. Every active co-singleton must occur in each basis family: otherwise the omitted active point would be in all bases. This conclusion is unchanged if the full active set also occurs.

A nonempty union of claw edges is a center plus a nonempty leaf set. In projected trace 00 this forces all seven such active masks, each with every nonempty witness tag ($u,v,uv$), giving 21 rows of $H$. In either singleton trace $10,01$ at least the center plus any two leaves, or all three leaves, is forced with every tag by adjoining bases. The double trace $11$ contains the same four masks with all tags: use the co-singleton basis with the same omitted leaf on both sides. Thus there are $21+3\cdot12=57$ guaranteed physical packet rows, all with empty inactive trace. They are disjoint from the $n$ marked shell rows (which are full or co-singletons), and from the four witness-free lifts of the remaining edge bases. Hence
\[
  |H|\ge n+61,\qquad \text{unpaid $H$ budget}\ \le s=19-n.
\]
It suffices to consider $15\le n\le19$, and then $s\le4$.

## Charge inactive fibers against the same slack

Except for at most **three** rows, a member $R$ of $L$ with a witness tag cannot contain an active edge. Indeed the witness-bearing edge packet is in $H$, and $R$ containing it would belong to $H$ by the upper-ideal rule. Then $R\in P_x$, where there are only three tagged bases. Set aside at most three such rows. Also, any $R$ containing a tight mark $y$ or $z$ contains a basis of that mark and thus at least three active vertices. Empty $R$ is allowed; all other $R$ have rank at least four.

Fix one inactive trace $J\subseteq I$ of $R$, and project the rest of $R$ onto the eight bits (four active, two witness, two tight). Adjoin each of the 57 already paid packets to $R$. The unions lie in $H$ and retain inactive trace $J$. If $J$ is empty, discard the already paid packet masks. If $J=I$, discard full masks and all co-singleton masks as shell. If it is missing exactly one inactive coordinate, discard only the full eight-bit mask (the shell row missing that inactive coordinate). Otherwise discard nothing. The remaining masks cost one unpaid physical $H$ row each; they carry a witness so cannot overlap a witness-free lift. Multiple $L$ candidates in one trace share the union of their required masks, and different inactive traces spend disjoint slack.

Here are the upper capacities from the eight-bit gate, with the $s'$ column giving the maximum number of $L$ candidates if at most $s'$ unpaid rows are available in that trace. For a nonempty trace the rank floor is *ignored*, enlarging the candidate set without excluding any physical row.
\[
\begin{array}{c|rrrrr}
 &s'=0&1&2&3&4\\\hline
 \varnothing&32&32&32&32&32\\
 \text{missing at least two inactive points, nonempty}&0&1&2&5&6\\
 \text{missing exactly one inactive point}&1&2&5&6&7\\
 I&7&8&11&12&15
\end{array}
\]
The replay groups candidates by their requirements and enumerates every attainable union of size at most four (monotone, so nothing over budget can help). Each capacity is at most its zero-budget value plus $2s'$. Summing across traces with a **single** slack pool and restoring the three set-aside exceptions gives
\[
 |L|\le32+|I|+7+2(19-n)+3=71-n\le56,
\]
contrary to $|L|=81$. No global Frankl bound follows.

## Exact replay

```js
const H=[];
for(const t of [0,64,128,192])for(let a=3;a<16;a+=2)
 if(t===0||[7,11,13,15].includes(a))
  for(const w of [16,32,48])H.push(t|w|a);
if(H.length!==57)throw Error("packet size");
const hset=new Set(H),pop=x=>x?1+pop(x&(x-1)):0;
const key=A=>[...new Set(A)].sort((a,b)=>a-b).join(",");
const parse=k=>k?k.split(",").map(Number):[];
const want=[[32,32,32,32,32],[0,1,2,5,6],[1,2,5,6,7],[7,8,11,12,15]];
for(let type=0;type<4;type++){
 let base=0;const weights=new Map;
 for(let b=0;b<256;b++){
  const a=b&15,w=b&48,t=b&192;
  if((type===0&&b&&pop(b)<4)||(t&&pop(a)<3)||(w&&(a&1)&&(a&14)))continue;
  const k=key(H.map(x=>x|b).filter(x=>
   type===0?!hset.has(x):type===1?true:type===2?x!==255:pop(x)<7));
  if(!k){base++;continue;}
  if(parse(k).length<=4)weights.set(k,(weights.get(k)||0)+1);
 }
 const states=new Set([""]);
 for(const k of weights.keys())for(const U of [...states]){
  const v=key([...parse(U),...parse(k)]);
  if(parse(v).length<=4)states.add(v);
 }
 const ans=Array(5).fill(0);
 for(const v of states){
  const U=parse(v);
  let q=base;
  for(const [k,w] of weights)if(parse(k).every(x=>U.includes(x)))q+=w;
  for(let j=U.length;j<=4;j++)ans[j]=Math.max(ans[j],q);
 }
 if(String(ans)!==String(want[type])||ans.some((x,i)=>x>ans[0]+2*i))
  throw Error([type,ans]);
}
```
