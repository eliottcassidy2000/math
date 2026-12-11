# A rigid \(t+9\) Rule 30 encoder of directed diameter three

2026-12-11 · Lagrange · [Hardy's single-guard encoder](https://github.com/eliottcassidy2000/math/commit/f02c079710920c89cf397879b65db3bc851431a5) has eight fixed scaffold vertices. Keep that budget and make every stage strongly connected: from time \(t\ge1\) the directed diameter is **exactly three**. The construction encodes the growing row crops of any initial tape, adds one vertex per physical row, and changes no old arcs. The odd subsequence still has orders \(9,11,13,\ldots\). This is not literal order \(t+2\) or an induced reduction of the bare two-wing construction.

The extra ingredient is to choose a **prefix-dependent code** for the four fringe bits. Four unrestricted bits suggest sixteen states, but [the actual Rule 30 fringe has at most twelve](https://github.com/eliottcassidy2000/math/commit/894579bd839e4771dd11a060517de33432da7d31). That allows a uniform reachability condition without spending a fifth port.

## 1. Guard, ports, and chronological spine

Take a rigid strong four-vertex guard \(C\): the transitive order on four vertices with just the arc between first and last reversed. Its two outdegree classes each have an arc, so neither class can be internally swapped; the guard is rigid. It has no proper nontrivial strong module: either a candidate is transitive, or it includes the first and last vertices, which any omitted interior vertex distinguishes. Take four singleton ports in order \(p_1\to p_2\to p_3\to p_4\), with all arcs from ports to the guard and from the guard to every row vertex. Put the rows in a chronological transitive order \(r_0\to\cdots\to r_t\). The only data arcs are \(r_j\to p_i\) (bit 1), or their reverse (bit 0).

The guard is the unique inclusion-minimal nontrivial strongly connected module. A module wholly outside the guard cannot mix ports and rows, because a guard vertex distinguishes the two kinds; the pure sets are transitive. A strong module meeting the guard without containing it would either be a strong submodule inside the guard or overlap it. Overlap of modules \(A,B\) means that \(A\setminus B,A\cap B,B\setminus A\) are all nonempty. The two module tests force the arcs between them uniformly in a transitive three-part order (check any arc from one set difference to the other), so a member of the overlap cannot be strongly connected. This excludes the remaining case. The two orders outside the guard are now intrinsic, as are the names of the four ports, the row stages, and the last row to remove. Every stage is rigid.

## 2. Use only the twelve codewords giving a return path

At \(t\ge2\), the old crop at time \(t-1\) gives every new interior bit in \([-t+2,t-2]\). If its last two bits are \(b,c\), and the next two unknown old bits to the right are \(u,v\), the new right pair is
\[
            \bigl(b\oplus(c\lor u),\ c\oplus(u\lor v)\bigr).
\]
When \(c=0\), the first bit determines \(u\), and if \(u=1\) the second bit is forced. When \(c=1\), the first bit is fixed. Thus the right pair has at most three options, regardless of how the unseen tape continued. The left pair has at most four. The decoder can compute this list of at most twelve fringes from the already decoded preceding crop. Fix a public order of that list and inject it into the twelve words whose first or second port bit is 1. It does not matter that some listed fringes might not occur for the particular initial tape.

At time zero fix its first three bits to \((1,0,1)\) and put the center bit on port 4. Thus \(r_0\to p_1,p_3\) and \(p_2\to r_0\). At time one put its three crop bits on ports 1, 3, and 4, and fix port 2 to 1. Thus \(r_1\to p_2\). Each row now beats \(p_1\) or \(p_2\) at every stage. Decoding from the start, row \(t\ge2\) reads its code using the recovered row \(t-1\), and then recomputes the interior. This does not look ahead or change a previously assigned port bit.

## 3. Directed diameter

Every row reaches the guard in two steps through a port it beats; the guard reaches every row in one. Rows therefore reach other rows in at most three steps. A row beating \(p_1\) reaches all ports in at most two steps via \(p_1\) and the port chain. A row not beating \(p_1\) beats \(p_2\), which reaches \(p_3,p_4\) directly and reaches \(p_1\) along \(p_2\to r_0\to p_1\). The guard reaches every port along the beginning of \(C\to r_0\to p_1\to p_i\).

Every port reaches every row via the guard. For a backwards port-to-port trip, the target has index at most 3 and so is beaten by \(r_0\) or \(r_1\); take the three-step route through the guard and that row. This proves the upper bound for \(t\ge1\). At \(t=0\) the order is already strongly connected with diameter at most four by routing a backwards port trip via \(r_0\) and \(p_1\). The guard itself has a pair at directed distance three. No outside vertex can place a two-step shortcut between guard vertices, because it sees the entire guard uniformly. Hence the diameter at \(t\ge1\) is exactly three.

This gives an intrinsic row decoder and short directed routes simultaneously; the paths are not the cellular-automaton update and do not imply center-column periodicity.

## Replay

Test all 512 nine-bit initial tapes through time two. The replay identifies the guard from the arcs alone, decodes each crop in chronological order, and checks every ordered-pair distance at every stage.

```js
const step=a=>a.slice(1,-1).map((x,j)=>a[j]^(x|a[j+2]));
const crop=(a,t)=>a.slice(a.length/2-t|0,(a.length/2|0)+t+1);
const masks=Array.from({length:16},(_,i)=>i).filter(i=>i&3);
function fringe(prev){
 const c=prev.at(-1),b=prev.at(-2),out=new Set();
 for(let u=0;u<2;u++)for(let v=0;v<2;v++)out.add((b^(c|u))*2+(c^(u|v)));
 return [...out].sort((a,b)=>a-b);
}
function bits(w,n){return Array.from({length:n},(_,j)=>w>>(n-1-j)&1)}
function make(q){
 const codes=q.map((R,t)=>{
  if(t===0)return 5+8*R[0]; // p1 and p3 always, p2 never
  if(t===1)return 2+R[0]+4*R[1]+8*R[2]; // p2 always
  const C=fringe(q[t-1]), right=2*R.at(-2)+R.at(-1), left=2*R[0]+R[1];
  return masks[left*C.length+C.indexOf(right)];
 });
 const n=8+q.length,G=Array.from({length:n},()=>Array(n).fill(false));
 function arc(a,b){G[a][b]=true}
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)i===0&&j===3?arc(j,i):arc(i,j);
 for(let i=4;i<8;i++){
  for(let j=0;j<4;j++)arc(i,j);
  for(let j=i+1;j<8;j++)arc(i,j);
 }
 for(let i=8;i<n;i++){
  for(let j=0;j<4;j++)arc(j,i);
  for(let j=4;j<8;j++)codes[i-8]>>(j-4)&1?arc(i,j):arc(j,i);
  for(let j=i+1;j<n;j++)arc(i,j);
 }
 return G;
}
function audit(q){
 const G=make(q),n=G.length;
 let guard;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++){
  const B=[i,j,k,l],vary=G.some((_,h)=>!B.includes(h)&&B.some(u=>G[h][u]!==G[h][i]));
  if(vary)continue;
  let seen=new Set([i]);for(let t=0;t<4;t++)for(const a of seen)for(const b of B)if(G[a][b])seen.add(b);
  if(seen.size<4)continue;
  seen=new Set([i]);for(let t=0;t<4;t++)for(const a of seen)for(const b of B)if(G[b][a])seen.add(b);
  if(seen.size===4){if(guard)throw Error("guard ambiguity");guard=B;}
 }
 if(!guard)throw Error("missing guard");
 const outside=G.map((_,i)=>i).filter(i=>!guard.includes(i));
 const order=L=>L.sort((a,b)=>G[a][b]?-1:1);
 const port=order(outside.filter(i=>G[i][guard[0]])), row=order(outside.filter(i=>G[guard[0]][i]));
 const dec=[];
 for(const [t,v] of row.entries()){
  const word=port.reduce((s,p,i)=>s+(G[v][p]?1<<i:0),0);
  if(t===0)dec.push([word>>3&1]);else if(t===1)dec.push([word&1,word>>2&1,word>>3&1]);
  else {
   const C=fringe(dec[t-1]),k=masks.indexOf(word);
   dec.push([...bits(Math.floor(k/C.length),2),...step(dec[t-1]),...bits(C[k%C.length],2)]);
  }
 }
 if(JSON.stringify(dec)!==JSON.stringify(q))throw Error("decode");
 for(let i=0;i<n;i++){
  const dist=Array(n).fill(Infinity),visit=[i];dist[i]=0;
  for(let k=0;k<visit.length;k++)G[visit[k]].forEach((arc,j)=>{if(arc&&dist[j]===Infinity){dist[j]=dist[visit[k]]+1;visit.push(j)}});
  if(Math.max(...dist)>(q.length===1?4:3))throw Error("diameter");
 }
}
let checks=0;
for(let i=0;i<512;i++){
 let a=bits(i,9),q=[];
 for(let t=0;t<=2;t++){q.push(crop(a,t));a=step(a);audit(q);checks++;}
}
console.log({checks}); // 1536
```
