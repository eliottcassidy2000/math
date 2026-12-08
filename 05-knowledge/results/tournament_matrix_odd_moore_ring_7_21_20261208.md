# The tournament spectrum as a graph of odd Moore cycles

December 8, 2026. Construction of the graph from binary square matrices, a 52-case structural certificate for 21, and exact one-hole counterexamples. This extends the [earlier count-fiber analysis](https://github.com/eliottcassidy2000/math/tree/fab3450b39c1202255a206db3d75426dc60ac94c/05-knowledge/results/chan_pak_count_fiber_grammar_and_hidden_cycle_trades_20261126/README.md).

## 1. Input matrices, states, and a local cyclic successor

An input is a binary square matrix \(B\) with
\[
 B+B^{\mathsf T}=\mathbf 1\mathbf 1^{\mathsf T}-I.
\]
In particular, each off-diagonal pair has one 1 and one 0, not two zeros and not two ones. Above a fixed input the states are themselves binary square matrices \(\operatorname{diag}(P,Q)\) of size \(2n\), with the following restrictions:

1. \(P,Q\) are entrywise supported by \(B\).
2. In each block \(M=P,Q\), the row sum at each vertex equals its column sum, and each is 0 or 1. Across both blocks, the sum of row capacities at a vertex is at most 1.
3. For each block \(M\), over \(\mathbb F_2\),
\[
   \operatorname{rank}(I+M)=\operatorname{rank}((I+M)^2).
\]

These conditions are exact: a balanced partial permutation is a union of disjoint directed cycles, and condition 2 keeps their vertex sets disjoint across the two colors. On a cycle of length \(\ell\), the kernels for \(I+M\) and \((I+M)^2=I+M^2\) have dimensions \(1\) and \(\gcd(\ell,2)\), respectively. Thus condition 3 excludes exactly the even cycles. It can be read as “no growth of the generalized fixed space at the second power,” a concrete version of the earlier cyclic nilpotent-chain idea. Make a directed cycle pack, mark each component by \(P\) or \(Q\), and you obtain one matrix state. There is no Hamiltonian path count in the definition.

To get a single cycle rather than all possible walk lengths, form a finite rooted tree on these states. Its root is \((0,0)\); the parent erases the last colored component in a fixed order on named components. It is legal by support, and every vertex has a unique parent. Give the children a fixed lexicographic order. Traverse this tree in depth-first order, **listing a vertex on entry at even depth and on exit at odd depth**. Join consecutive listed states, including last back to first. In an even-rooted subtree the resulting list starts at its root and ends at that root or one of its children; in an odd-rooted subtree the opposite holds. Between child sublists this gives tree distance at most three. So a ring step requires at most three whole-cycle insertions or deletions, not an arbitrary jump between a pair chosen by count. A graph of single insertions/deletions would be bipartite and could never itself have an odd cycle. This is an explicit special case of the [Hamiltonian cube construction](https://doi.org/10.4153/CMB-1968-037-0).

Use **only** the ring edges, not every possible edit edge. Take the disjoint union of these selected rings over input matrices, with each input \(B\) part of the vertex label. In the no-cycle case the lone zero state is isolated. Every other component is one simple odd cycle: exchange \(P,Q\) to pair up all nonzero states; only the empty one is fixed. The [Grinberg–Stanley odd-cycle-pack expansion](https://arxiv.org/abs/2307.05569) gives
\[
 \#\text{states}=\sum_{\mathcal C}2^{|\mathcal C|}=H(B)
\]
on tournament inputs. This counts paths without identifying each path with one particular matrix state. The cycles are constructed before a length is read; the equality, not the successor algorithm, uses the tournament identity.

Consequently a component of length \(h>1\) is a degree-2 Moore graph of diameter \((h-1)/2\). The ambient degree-2 Moore condition alone has **no** gap at 7 or 21. The gap concerns the additional existence of a tournament-matrix input.

## 2. The precise local obstruction at the only possible strong cores

Between strongly connected components, all tournament arcs point in their common linear order. Path counts multiply. The [Busch lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) \(H\ge5^{(n-1)/3}\) for a strong \(n\)-site tournament reduces a possible height 7 to a strong core of at most four vertices. The directed triangle has one triangle pack, and a strong four-tournament has two; the heights are 3 and 5. (Fix a directed 4-cycle and check its two free diagonals.) So 7 is absent. Then a height of 21 has only one nontrivial strong component, since otherwise the factorization requires a factor 7. Its order is at most six. At five sites the only strong heights are 9, 11, 13, 15 (five free chords with a directed Hamiltonian cycle fixed).

For six vertices, [Camion's theorem](https://www.imj-prg.fr/co/paul-camion/) permits fixing the directed boundary cycle \(0\to1\to2\to3\to4\to5\to0\). The only free data are the **nine** remaining binary chord cells. Cyclic relabeling and reverse-order relabeling combined with converse form a dihedral action on the chord words. Their fixed counts, rotations first, are \((512,0,8,0,8,0;0,32,0,32,0,32)\). Burnside leaves **52** marked-spine orbits. We do not identify these with 52 unmarked tournament isomorphism classes.

Let \(t\) count directed triangles, \(c\) directed pentagons, and \(b\) unordered disjoint pairs of directed triangles. Then \(H=1+2(t+c+2b)\). Here is the entire joint table on the 52 orbits:
| \(t\) | \(b:c\) (all possible \(c\) listed) |
|---:|:---|
| 4 | \(0:\{3,4\};\ 1:\{2\}\) |
| 5 | \(0:\{4\};\ 1:\{4,6\}\) |
| 6 | \(0:\{5,6\};\ 1:\{6,7\};\ 2:\{4,6,8\}\) |
| 7 | \(0:\{9\};\ 1:\{7,9\};\ 2:\{7\}\) |
| 8 | \(1:\{11,12\};\ 2:\{8\};\ 4:\{6\}\) |

Thus at \(t=4\) the ledger \(t+c+2b\) is at most 8; at \(t=5\) it is 9 with no disjoint pair and at least 11 with one; for \(t\ge6\) it is at least 11. The value 10 is specifically forbidden by joint arrangements; separate marginals do not forbid it. This gives a checkable finite explanation of 21 at all tournament orders, without assuming that 7 and 21 are the only gaps.

## 3. One missing matrix pair is enough to make either forbidden length

Exact examples, with row masks using bit \(j\) for column \(j\):

| Ring length | One-hole binary adjacency | Missing pair | Hamiltonian paths even in the partial digraph | Heights on restoring the two possible arcs |
|---:|---|---|---:|---:|
| 7 | \((2,20,25,17,1)\) | 13 | 7 | 9 and 9 |
| 21 | \((6,52,40,51,33,1)\) | 24 | 21 | 25 and 31 |

All other off-diagonal pairs still have exactly one 1. These relaxed matrices have pack ledgers \((t,c,b)=(2,1,0),(5,5,0)\), giving true selected cycles by the same successor. In these examples the count also equals the actual number of directed spanning paths; this equality is not guaranteed off the tournament domain.

These are the smallest possible matrix orders for realizing the two lengths by **one missing pair** with both the pack and path readings agreeing. Completing a hole cannot decrease either reading, and all tournaments on at most four sites have at most five paths; on at most five sites they have at most fifteen. At the minimum carrier orders (5 and 6), the complete sets of completion pairs **when both partial readings agree** are \(\{(9,9)\}\) and \(\{(23,41),(25,31),(25,33)\}\), respectively. This is a finite fixed-spine scan of all possible tournament completions and their single-arc deletions; witness labels, not just numerical completions, are replayable.

The most precise boundary here is therefore **one of every off-diagonal pair, with no unfilled contact**. The odd-cycle topology, capacity constraints, and generalized-fixed-space parity test all survive the one-hole modification, and the two forbidden lengths immediately appear. The wider conjecture remains whether every other odd length (including the isolated 1 case) has a tournament input.

## JavaScript replay

```js
function* boards(n){
 const e=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)e.push([i,j]);
 const R=Array.from({length:n},(_,i)=>((1<<n)-1)^((1<<(i+1))-1));yield [...R];
 for(let z=1;z<1<<e.length;z++){const [a,b]=e[31-Math.clz32(z&-z)];R[a]^=1<<b;R[b]^=1<<a;yield [...R];}
}
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function strong(R){const n=R.length;for(let v=0;v<n;v++){let s=1<<v,u=s;while(u){const a=u&-u;u^=a;const ne=R[31-Math.clz32(a)]&~s;u|=ne;s|=ne;}if(s!==(1<<n)-1)return false;}return true;}
function cycles(R,k){const n=R.length,F=(1<<n)-1,out=[];
 for(let a=0;a<n;a++){
   const allowed=F^((1<<(a+1))-1);
   function dfs(i,m,d){if(d===k){if(R[i]>>a&1)out.push(m|1<<a);return;}for(let b=R[i]&allowed&~m;b;b&=b-1){const z=b&-b;dfs(31-Math.clz32(z),m|z,d+1);}}
   dfs(a,0,1);
 }
 return out;
}
function dpath(r){
 const n=r.length,F=(1<<n)-1,t=new Int32Array((F+1)*n);
 for(let i=0;i<n;i++)t[(1<<i)*n+i]=1;
 for(let s=1;s<=F;s++)for(let b=s;b;b&=b-1){
  const i=31-Math.clz32(b&-b),v=t[s*n+i];if(!v)continue;
  for(let z=r[i]&~s;z;z&=z-1){const a=z&-z;t[(s|a)*n+31-Math.clz32(a)]+=v;}
 }
 let h=0;for(let i=0;i<n;i++)h+=t[F*n+i];return h;
}

const ok=x=>{if(!x)throw Error("certificate failed");};
function ledger(r){
 const T=cycles(r,3), C=cycles(r,5);let b=0;
 for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)if(!(T[i]&T[j]))b++;
 return [T.length,C.length,b];
}
const W=([t,c,b])=>1+2*(t+c+2*b);
for(let n=3;n<=5;n++){
 const h=[...new Set([...boards(n)].filter(strong).map(dpath))].sort((a,b)=>a-b);
 ok(h.join()===[null,null,null,"3","5","9,11,13,15"][n]);
}
const n=6,E=[],base=Array.from({length:n},(_,i)=>1<<((i+1)%n));
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(b-a!==1&&b-a!==n-1)E.push([a,b]);
function enc(r){return E.reduce((u,[a,b],i)=>u|(((r[a]>>b)&1)<<i),0);}
function transform(r,k,s){
 return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j).reduce((z,j)=>{
  const a=s?(k-i+n)%n:(k+i)%n,b=s?(k-j+n)%n:(k+j)%n;
  return z|((s?((r[b]>>a)&1):((r[a]>>b)&1))<<j);
 },0));
}
const fixed=Array(12).fill(0),seen=new Set(),st={};
for(let u=0;u<512;u++){
 const r=[...base];E.forEach(([a,b],i)=>{if(u>>i&1)r[a]|=1<<b;else r[b]|=1<<a;});
 const q=[];
 for(const s of [0,1])for(let k=0;k<6;k++){const v=enc(transform(r,k,s));q.push(v);if(v===u)fixed[6*s+k]++;}
 const rep=Math.min(...q);if(seen.has(rep))continue;seen.add(rep);
 const I=ledger(r);ok(W(I)===dpath(r)&&W(I)!==21);
 const key=I[0]+","+I[2];(st[key]??=new Set()).add(I[1]);
}
ok(seen.size===52&&fixed.join()==="512,0,8,0,8,0,0,32,0,32,0,32");
console.log(Object.fromEntries(Object.entries(st).sort().map(([k,v])=>[k,[...v].sort((a,b)=>a-b)])));
for(const [g,max] of [[7,5],[21,6]]){
 const pairs=new Set();
 for(let n=3;n<=max;n++)for(const r of boards(n))for(let a=0;a<n;a++)for(let b=0;b<n;b++)if(r[a]>>b&1){
  const q=[...r];q[a]^=1<<b;
  if(dpath(q)!==g||W(ledger(q))!==g)continue;
  const s=[...q];s[b]|=1<<a;pairs.add([dpath(r),dpath(s)].sort((a,b)=>a-b).join(","));
 }
 ok([...pairs].sort().join(";")===(g===7?"9,9":"23,41;25,31;25,33"));
}
function ring(r){
 const opts=[];for(let k=3;k<=r.length;k+=2)for(const mask of cycles(r,k))opts.push(mask,mask);
 // Each array position is a distinct cycle and color, even when the supports coincide.
 const order=[];
 function go(s,used,l){
  if(s.length%2===0)order.push(s);
  for(let i=l;i<opts.length;i++)if(!(used&opts[i]))go([...s,i],used|opts[i],i+1);
  if(s.length%2)order.push(s);
 }
 go([],0,0);
 for(let j=0;j<order.length;j++){
  const a=order[j],b=order[(j+1)%order.length],d=a.filter(x=>!b.includes(x)).length+b.filter(x=>!a.includes(x)).length;
  ok(d<=3);
 }
 return order.length;
}
for(const [r,g] of [[[2,20,25,17,1],7],[[6,52,40,51,33,1],21]]){
 ok(ring(r)===g&&dpath(r)===g);
}
console.log("all matrix and ring checks passed");
```
