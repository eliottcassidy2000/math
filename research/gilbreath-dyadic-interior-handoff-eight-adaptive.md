# The nine-cell handoff bank drops to eight with feedback

Keep the [physical terminal-cut model](https://github.com/eliottcassidy2000/math/blob/bc4e09acce1e77bea78545c0cfb00b986b77f074/research/gilbreath-dyadic-interior-handoff-exact-fixed-fault-price.md). The seed is certified in {0,4}, the old wall entry is 1, and the handoff asks for the XOR of the extreme seed bits. Query distinct positive lower-depth dyadic cells, with one wrong report. The fixed minimum is nine. Feedback gives **eight for every T=2^m≥8**. Eight is exact at T=8 and, at any larger T, when the menu is restricted to the three depths T/8,T/4,T/2. A seven-read strategy using some still lower depth at larger T is not ruled out here.

The distinction mirrors the atlas [one-lie physical cut detector](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cut-codes/physical-cut-detection-one-lie-petersen.md) and the [known-fault-location flags](gilbreath-two-colour-handoff-adaptive-one-lie-exact.md), but every query here is itself a cell.

## Eight physical reads without a repeated tap

Measure positions in eighths of the hull; a query ab is the edge parity between a and b. Start with 01 and the cycle 24,48,86,62.
- If the cycle XOR is **odd**, the single error was spent on that cycle, so 01 is correct. Query 13,37,78. Their path with 01 is entirely truthful and gives the terminal parity.
- If the cycle XOR is **even**, every cycle report is correct: one error on a cycle would make it odd. Query 12,02, making the triangle 012 with the already read edge 01. If the triangle XOR is even, all its reports are correct and path 0248 gives the target. If it is odd, the lie was spent on that triangle. Query 04 and use the now truthful path 048.

The branches cost 8, 7 and 8 respectively. The starting edge 01 is not wasted: it belongs to the fallback path on an odd square, and to the fault-detecting triangle on an even square. The decisive state is where the lie was spent, not the full seed. Scaling multiplies each endpoint by T/8, so all queried lengths remain positive powers of two.

## Seven is a universal lower bound, even with deeper menus

Follow the all-zero transcript and truncate it at the earliest valid stopping point. Its queried graph must already contain two edge-disjoint terminal paths. At five edges there is exactly one such menu, the cycle made by paths (0,4,8) and (0,2,6,8), in eighths: a two-edge path must use both half steps, and the disjoint three-edge path must therefore use both quarter endpoint steps and the half step between them. Without a two-edge path the total is at least six.

Suppose the last all-zero report, on e, is changed to a one. Any successful completion along further zeros has to leave two terminal-disjoint paths **after deleting e**. Indeed all separating cuts in the already-complete all-zero menu have size at least two. The one-positive transcript still fits the zero seed with one lie, and excluding a seed of terminal parity one now requires at least three queried edges in each separating cut containing e. The other cuts already have at least two. If the all-zero path takes six reads, a six-read strategy cannot do this: deleting e would make the earlier stopping point valid. If it takes five reads, one extra edge is also insufficient: deleting e would leave at most five, but the unique five-edge menu contains e. Thus at least seven reads are necessary at every width. The only unresolved unrestricted budget at wider widths is seven versus eight.

## Exact seven-read exclusion for three depth rows

At T=8 there are exactly twenty possible edges, and the terminal graph is on vertices 0,…,8. After any transcript, try leaving the reports as given or flipping exactly one of its reports. Each surviving case is a system b_a XOR b_b=y_ab. A connected component admits an assignment iff all its cycle XORs vanish, and the terminal difference is forced exactly when 0 and 8 are connected. So the union of possible terminal bits is obtained by a parity union-find with one trial per possible lie location plus the no-lie case.

For the minimax step, try each unused physical edge, keeping both answers unless it joins two previously separate components. On such an edge, flipping all seed bits in one component gives a bijection between the complete continuations under its two answers, possibly swapping the names of the terminal bits. The worst remaining depth is unchanged, so only one answer needs checking. Histories with the same queried set and reported bits have the same future options. This exact recurrence rejects depth seven (60,559 distinct stored nonterminal losing states with the traversal below). At a larger T using only the three depths, all edges stay in address residue classes modulo T/8. The terminals lie in the same nine-vertex class, which is exactly the T=8 instance. Queries in other classes cannot help in the worst case: give them a fixed truthful all-zero transcript and simulate them for free in a strategy on the terminal class.

```js
const E=[];
for(const h of [1,2,4])for(let a=0;a+h<=8;a++)E.push([a,a+h]);
const bad=new Set();
function find(p,x){while(p[x]!==x)x=p[x];return x;}
function possible(edges,y) {
  let flags=0;
  for(let flip=-1;flip<edges.length;flip++){
    const p=Array.from({length:9},(_,i)=>i), bit=Array(9).fill(0);
    function locate(x){let b=0;while(p[x]!==x){b^=bit[x];x=p[x]}return [x,b]}
    let good=true;
    for(let j=0;j<edges.length;j++){
      const [a,b]=E[edges[j]], [A,x]=locate(a), [B,z]=locate(b);
      const want=(y>>edges[j]&1)^(j===flip);
      if(A===B){if((x^z)!==want){good=false;break}}
      else{p[A]=B;bit[A]=x^z^want}
    }
    if(good){const [a,x]=locate(0),[b,z]=locate(8);flags|=a===b?(1<<(x^z)):3}
    if(flags===3)break;
  }
  return flags;
}
function win(M,y,left) {
  const key=M*1048576+y;
  if(bad.has(key))return false;
  const edges=E.flatMap((_,i)=>M>>i&1?[i]:[]);
  if(possible(edges,y)!==3)return true;
  if(!left)return false;
  const p=Array.from({length:9},(_,i)=>i);
  for(const j of edges){let [a,b]=E[j];p[find(p,a)]=find(p,b)}
  for(let i=0;i<E.length;i++)if(!(M>>i&1)){
    const [a,b]=E[i], N=M|1<<i;
    if(win(N,y,left-1)&&(find(p,a)!==find(p,b)||win(N,y|1<<i,left-1)))return true;
  }
  bad.add(key);return false;
}
if(win(0,0,7))throw Error("unexpected seven-read strategy");
console.log(bad.size);
```

Independent direct verification of the displayed upper strategy checks every seed modulo global complement and each possible lie position (2,304 cases):

```js
let tested=0,high=0;
for(let s=0;s<256;s++)for(let fault=-1;fault<8;fault++){
  let q=0; const ask=(a,b)=>(((s>>a)^(s>>b))&1)^(q++===fault);
  const z=ask(0,1), a=ask(2,4), b=ask(6,8), c=ask(2,6), d=ask(4,8);
  let res;
  if(a^b^c^d){const h=ask(7,8),i=ask(1,3),j=ask(3,7);res=z^h^i^j}
  else {
    const e=ask(1,2),f=ask(0,2);
    if(z^e^f)res=ask(0,4)^d;
    else res=f^a^d;
  }
  if(res!==(s&1))throw Error("upper");
  tested++;high=Math.max(high,q)
}
console.log(tested,high);
```

This prices a handoff on a supplied capped hull. It neither supplies that cap on primes nor proves that endpoint-safe checks rule out earlier wall excursions.
