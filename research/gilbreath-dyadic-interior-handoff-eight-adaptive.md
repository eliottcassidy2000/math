# The nine-cell handoff bank drops to eight with feedback

Keep the [physical terminal-cut model](https://github.com/eliottcassidy2000/math/blob/bc4e09acce1e77bea78545c0cfb00b986b77f074/research/gilbreath-dyadic-interior-handoff-exact-fixed-fault-price.md). The seed is certified in {0,4}, the old wall entry is 1, and the handoff asks for the XOR of the extreme seed bits. Query distinct positive lower-depth dyadic cells, with one wrong report. The fixed minimum is nine. Feedback gives **eight for every T=2^m≥8**. Eight is exact at T=8 and, at any larger T, when the menu is restricted to the three depths T/8,T/4,T/2. The all-width lower bound is proved independently by a width-16 reduction below.

The distinction mirrors the atlas [one-lie physical cut detector](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cut-codes/physical-cut-detection-one-lie-petersen.md) and the [known-fault-location flags](gilbreath-two-colour-handoff-adaptive-one-lie-exact.md), but every query here is itself a cell.

## Eight physical reads without a repeated tap

Measure positions in eighths of the hull; a query ab is the edge parity between a and b. Start with 01 and the cycle 24,48,86,62.
- If the cycle XOR is **odd**, the single error was spent on that cycle, so 01 is correct. Query 13,37,78. Their path with 01 is entirely truthful and gives the terminal parity.
- If the cycle XOR is **even**, every cycle report is correct: one error on a cycle would make it odd. Query 12,02, making the triangle 012 with the already read edge 01. If the triangle XOR is even, all its reports are correct and path 0248 gives the target. If it is odd, the lie was spent on that triangle. Query 04 and use the now truthful path 048.

The branches cost 8, 7 and 8 respectively. The starting edge 01 is not wasted: it belongs to the fallback path on an odd square, and to the fault-detecting triangle on an even square. The decisive state is where the lie was spent, not the full seed. Scaling multiplies each endpoint by T/8, so all queried lengths remain positive powers of two.

## Seven is a universal lower bound, even with deeper menus

Follow the all-zero transcript and truncate it at the earliest valid stopping point. Its queried graph must already contain two edge-disjoint terminal paths. At five edges there is exactly one such menu, the cycle made by paths (0,4,8) and (0,2,6,8), in eighths: a two-edge path must use both half steps, and the disjoint three-edge path must therefore use both quarter endpoint steps and the half step between them. Without a two-edge path the total is at least six.

Suppose the last all-zero report, on e, is changed to a one. Any successful completion along further zeros has to leave two terminal-disjoint paths **after deleting e**. Indeed all separating cuts in the already-complete all-zero menu have size at least two. The one-positive transcript still fits the zero seed with one lie, and excluding a seed of terminal parity one now requires at least three queried edges in each separating cut containing e. The other cuts already have at least two. If the all-zero path takes six reads, a six-read strategy cannot do this: deleting e would make the earlier stopping point valid. If it takes five reads, one extra edge is also insufficient: deleting e would leave at most five, but the unique five-edge menu contains e. Thus at least seven reads are necessary at every width. The independent width-16 reduction below rules out seven as well.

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

## All widths: independent reduction to 16

[Fermat's all-width case proof](https://github.com/eliottcassidy2000/math/blob/2a1fedf9978d1af5b4d37ce874cb4f7a5eab6696/research/fermat-gilbreath-eight-adaptive-literal-cells-all-dyadic-widths.md) gives the decisive exclusion directly. The following alternative compresses **every** potential seven-read strategy to a single 49-edge graph (width 16). It provides an independent computational verification.

**Short honest certificates.** A valid strategy of depth seven can be truncated at its first decisive transcript. On any entirely truthful run it must stop by read six: otherwise the actual seed could report either value on the last read (its lie is unused), and any conflicting seed still possible at the penultimate node could give its truthful last answer. Therefore every honest run has two disjoint terminal paths among at most six reads; gauge the truthful parities to zero to apply the terminal-cut condition. The lengths of the two paths are (2,3), (2,4), or (3,3). For (2,3) and (3,3) all used edges have length 1/2 or 1/4 of the hull. For (2,4), the short path uses both terminal half-edges, so the two outer steps of the four-edge path each have size at most 1/4. If their sum is below 1/4, the two inner signed powers would have sum strictly between 3/4 and 1, impossible. If the sum equals 1/4 without using a quarter edge, both outer steps are 1/8. If one outer step is 1/4 and the other is a smaller dyadic δ, the two inner steps must be 1/2 and 1/4−δ, forcing δ=1/8. With both outer steps 1/4, the two inner steps are both 1/4. In every case **the whole path pair is on the eighth-grid**. It follows that throughout any coherent prefix there has been at most one read not between eighth-grid vertices, since a coherent prefix extends to an honest run.

**Compress the promise, not the reports.** Assign an arbitrary bit to each eighth-grid point and an independent bit to each *open* eighth interval; restrict the original seed to be constant within each of those intervals. Map each open interval to its midpoint, leaving the eighth-grid points where they are. This gives the width-16 board. A dyadic edge of length at least one eighth keeps its length, and an edge of smaller length maps to a loop, a half-eighth edge, or a one-eighth edge. No edge with an endpoint outside the eighth-grid maps to an edge with both endpoints on it. For T≥16 every assignment on the compressed board corresponds to a seed of the required width.

**No hidden physical rereads.** Before any inconsistent reply there is at most one read off the eighth-grid. Simulate its loop (if any) by a free truthful zero; otherwise all simulated edges so far are distinct. The first inconsistent reply must be on an eighth-grid edge and expose an odd cycle there: a single off-grid edge cannot belong to a cycle in a graph otherwise consisting of core edges. In particular, no off-grid report so far could be the lie. Once inconsistency is found, the single lie must have been spent on a core edge, and all off-grid comparisons are truthful. If a later mapped edge repeats a previous one, it cannot be a core edge: only genuine core edges map to core edges and the original strategy never repeats them. Thus the simulator can reuse the *known truthful* value of the off-grid edge without rereading, or use zero for a loop. This simulates the whole strategy at width 16 using at most seven actual reports. Consequently a seven-read lower bound at width 16 implies it at all wider widths.

**Exact width-16 replay.** The same parity union-find minimax recurrence is used. On an all-zero prefix only subsets of a legal six-edge certificate need be considered. Such a certificate contains two disjoint paths of combined length at most six, and may have one extra edge if the paths use five. Enumerating paths of length at most four builds the exact admissible subset list for this necessary test. The replay finds 1,756 listed subsets and 44,865 stored losing states.

```js
const V=17,T=V-1,E=[];
for(const h of [1,2,4,8])for(let a=0;a+h<=T;a++)E.push([a,a+h]);
const winners=new Set(),eligible=[];
function paths(x, seen, mask,k){
 if(x===T){eligible.push([mask,k]);return;}
 if(k===4)return;
 for(let j=0;j<E.length;j++){
  const [a,b]=E[j],w=x===a?b:x===b?a:-1;
  if(w>=0&&!(seen>>w&1))paths(w,seen|1<<w,mask|1n<<BigInt(j),k+1)
 }
}
paths(0,1,0n,0);
function subs(m){for(let s=m;;s=(s-1n)&m){winners.add(s);if(!s)break}}
for(const [a,i] of eligible)for(const [b,j] of eligible)if(i+j<=6&&!(a&b)){
 const w=a|b;subs(w);if(i+j===5)for(let t=0;t<E.length;t++)subs(w|1n<<BigInt(t))
}
const bad=new Set();
function find(p,x){while(p[x]!==x)x=p[x];return x;}
function possible(edges,y) {
  let flags=0;
  for(let flip=-1;flip<edges.length;flip++){
    const p=Array.from({length:V},(_,i)=>i), bit=Array(V).fill(0);
    function locate(x){let b=0;while(p[x]!==x){b^=bit[x];x=p[x]}return [x,b]}
    let good=true;
    for(let j=0;j<edges.length;j++){
      const [a,b]=E[edges[j]], [A,x]=locate(a), [B,z]=locate(b);
      const want=(Number(y>>BigInt(edges[j])&1n))^(j===flip);
      if(A===B){if((x^z)!==want){good=false;break}}
      else{p[A]=B;bit[A]=x^z^want}
    }
    if(good){const [a,x]=locate(0),[b,z]=locate(T);flags|=a===b?(1<<(x^z)):3}
    if(flags===3)break;
  }
  return flags;
}
function win(M,y,left) {
  const key=(M<<BigInt(E.length))|y;
  if(bad.has(key))return false;
  const edges=E.flatMap((_,i)=>M>>BigInt(i)&1n?[i]:[]);
  if(possible(edges,y)!==3)return true;
  if(!left)return false;
  if(y===0n&&!winners.has(M)){bad.add(key);return false;}
  const p=Array.from({length:V},(_,i)=>i);
  for(const j of edges){let [a,b]=E[j];p[find(p,a)]=find(p,b)}
  for(let i=0;i<E.length;i++)if(!(M>>BigInt(i)&1n)){
    const [a,b]=E[i], B=1n<<BigInt(i), N=M|B;
    if(win(N,y,left-1)&&(find(p,a)!==find(p,b)||win(N,y|B,left-1)))return true;
  }
  bad.add(key);return false;
}
if(win(0n,0n,7))throw Error("unexpected seven-read strategy");
console.log({bad:bad.size,reachable:winners.size});
```

Together with the scaled eight-read strategy, this settles the unrestricted physical menu at every dyadic width T≥8. The known capped hull is still a premise.

This prices a handoff on a supplied capped hull. It neither supplies that cap on primes nor proves that endpoint-safe checks rule out earlier wall excursions.
