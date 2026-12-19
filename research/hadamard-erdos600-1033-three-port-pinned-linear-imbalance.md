# A linear three-port balancing obstruction with pinned incidence

This strengthens [the branching exchange trap](https://github.com/eliottcassidy2000/math/blob/bc5097b7259e726654c1cd57ac219930895fe759/research/hardy-erdos-1033-three-port-branching-exchange-trap.md). In the tripartite book/triangle template, use three distinct B neighbors and one C neighbor per A row, fix the whole A–B incidence, and take |C|=2 with B×C complete. The original three-port trap goes away when local remainders are allowed to change. The present obstruction survives **all** choices on C, not merely exchanges preserving local remainders. It does not disprove balancing when A–B incidence may be redesigned, or settle #600 or #1033.

## Theorem
For every integer Δ≥1 there is a fixed instance with |A|=9Δ−2, |B|=12Δ−3, all B having either two or three A neighbors, and exactly two full-triangle-support fills (interchanged by swapping C). In either fill the two C labels occur 5Δ−1 and 4Δ−1 times, a difference of Δ. The optimal whole-graph book cap is 3, with every B–C book of size 1 or 2. The maximum triangle degree sum is |B|+(5Δ−1)+9: it is floor(Δ/2) larger than a balanced C marginal would give on the same B incidence. In the class where degree-two boards alone connect all rows and all B–C books are ≤2, the order lower bound |A|≥9Δ−2 for this imbalance mechanism is sharp.

## Construction and exact obstruction
Make a path alternating between large-class and small-class A vertices, starting and ending large, with l=4Δ−1 small vertices and l+1 large vertices. Attach Δ−1 extra large leaves at distinct small vertices on the path. The resulting tree has k=5Δ−1 large and l small vertices, maximum degree three. Give every tree edge its own B board adjacent to its two endpoints. Full triangle support for both edges from that B board to C forces the endpoints to use opposite C labels. The tree is connected, so these constraints fix the colors up to global interchange.

To give every A exactly three B neighbors, there are 3Δ free incidence slots on small vertices and 6Δ on large ones. Group these into 3Δ triples, each one small slot and two distinct large vertices. This is possible by listing large slots in vertex blocks (each of length ≤2) and pairing position i with i+3Δ. Make each triple a B board. Every triple receives both C labels under the forced coloring, and all A–B and A–C edges also lie in triangles. Each A–C edge has exactly three pages, so global cap three is both a lower bound and achieved. At a vertex B of the triple kind the degree is 5, every A degree is 4, and the higher C degree is |B|+k. Full coverage puts a max-degree B and the higher-degree C together in some triangle. This proves the exact stated objective.

## Size lower bound in the connected two-board lane
Let k=l+Δ be the two forced C sizes and let e be the number of degree-two B boards. Connectedness gives e≥k+l−1. Sum large-minus-small incidences over the B boards; it equals 3Δ. Two-boards contribute 0. Under full coverage and B–C cap two, a four-board contributes 0 and a three-board contributes +1 or −1. Thus at least 3Δ three-boards must have two large and one small endpoint. At least 3Δ small slots are used outside the two-boards. The available small slots are 3l−e≤l−Δ+1, so l≥4Δ−1. Our construction attains all inequalities.

## Replay
The generator checks 240,600 B boards across Δ=1,...,200. For Δ=2 the smallest witness in this lane has 16 A rows, 21 B boards, and C counts 7 and 9; 8 and 8 is impossible even with unrestricted per-block phase changes.
```js
function build(D){
 const l=4*D-1,k=5*D-1, boards=[];
 for(let i=0;i<l;i++){boards.push([i,l+i],[i,l+i+1]);}
 for(let j=0;j<D-1;j++)boards.push([j,l+l+1+j]);
 const cnt=Array(l+k).fill(0);for(const b of boards)for(const v of b)cnt[v]++;
 const low=[],hi=[];for(let i=0;i<l+k;i++)for(let c=cnt[i];c<3;c++)(i<l?low:hi).push(i);
 if(low.length!==3*D||hi.length!==6*D)throw Error("slot count");
 for(let i=0;i<3*D;i++)boards.push([low[i],hi[i],hi[3*D+i]]);
 return {l,k,boards};
}
function audit(){
 let n=0;
 for(let D=1;D<=200;D++){
  const {l,k,boards}=build(D), N=l+k;
  const d=Array(N).fill(0),H=Array.from({length:N},()=>[]);
  for(const b of boards){
   if(new Set(b).size!==b.length||!b.some(v=>v<l)||!b.some(v=>v>=l))throw Error("board");
   for(const v of b)d[v]++;
   if(b.length===2){H[b[0]].push(b[1]);H[b[1]].push(b[0]);}
  }
  const seen=new Set([0]),Q=[0];for(let j=0;j<Q.length;j++)for(const v of H[Q[j]])if(!seen.has(v)){seen.add(v);Q.push(v)}
  if(d.some(v=>v!==3)||seen.size!==N||boards.length!==12*D-3||k-l!==D)throw Error("invariant");
  n+=boards.length;
 }return n;
}
console.log(audit());
```
