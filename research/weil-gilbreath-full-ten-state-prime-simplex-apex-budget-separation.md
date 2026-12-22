# Complete ten-state prime simplices: apex complexity changes even at the same output cardinality

Extend [the full three-slot two-unit prime simplex](https://github.com/eliottcassidy2000/abstract-structures/blob/17fdb32b0f52c1e7c3d44770e43ba0bcb8139ae9/abstract-concepts/gilbreath-actual-three-slot-two-unit-full-simplex.md) and [the four/five-slot one-unit prime families](https://github.com/eliottcassidy2000/math/blob/9647631415d7569d3b13db2a08593cf012604b48/research/weil-gilbreath-full-four-five-prime-simplices-and-two-unit-adaptive-table.md). All ten points of a four-slot mass-two simplex now occur as actual consecutive primes, twice over. Both examples have six distinct apex values, but the exact apex-read budgets differ.

Let w range over all four-coordinate weak compositions of two, indexed by unordered pairs i<=j (w=e_i+e_j). The two baselines are:

A: g=(5,1,3,2)+6w, Q=12, four gaps, full span 46; common ordered residues (7,5,7,1,5). The complete half-gap parity triangle is identical.

B: g=(12,1,3,3,2)+3(w_0,w_1,w_2,w_3,w_0), Q=6, five gaps; overlapping four-gap sums are (25,15) and common ordered residues (5,5,1,1,1,5). Parity triangles are not claimed identical.

| occupancy | A start | A apex | B start | B apex |
|---|---:|---:|---:|---:|
|2000|508867|13|177173|10|
|1100|371191|3|122789|8|
|1010|6427|1|134807|6|
|1001|4027|5|150929|10|
|0200|313507|7|237233|0|
|0110|308527|5|389117|4|
|0101|13567|1|185099|4|
|0020|222151|9|1005593|2|
|0011|381991|3|48623|0|
|0002|44371|7|216347|2|

Every member was rechecked by trial division through its last prime, including all intermediate integers. The known rolling sums and ordered residue words force precisely the ten states in each family by the [overlap simplex theorem](https://github.com/eliottcassidy2000/math/blob/0877ff6ff50eb5d0ff0ffc6643d92f8ce2df2065/research/weil-gilbreath-periodic-overlap-simplex-and-parity-extinction.md): subtract baseline, divide by q, enforce 4-periodicity and sum two. The baseline minimum in each class is at least one and at most q, excluding negative occupancies.

## Apex-specific read cost

In A exactly two fixed or adaptive span reads suffice (one read has only three possible values for the six outputs). Query x=w_0+w_1 and y=w_1+w_2. The complete table is

    (x,y)  -> apex
    (2,0)  -> 13
    (2,1)  -> 3
    (1,1)  -> 1
    (1,0)  -> 5
    (2,2)  -> 7
    (1,2)  -> 5
    (0,2)  -> 9
    (0,1)  -> 3
    (0,0)  -> 7.

The only collided occupancy pair is 1010 and 0101; both have apex 1. Thus the apex factors through the two named pair sums even though full occupancy requires three fixed queries. In B neither two fixed nor two adaptive spans suffice. Exhaust all six unordered boundary-edge query types (wrapping intervals reduce to their complement at known total mass). On each of the six possible first queries at least one response branch is unresolved by every possible single second query. Three coordinate reads always suffice to recover the full occupancy. This gives exact budget 3 on B. The number of distinct apex values by itself is insufficient to determine the number of named reads.

## Exact replay

```js
const W=[];for(let i=0;i<4;i++)for(let j=i;j<4;j++){let w=[0,0,0,0];w[i]++;w[j]++;W.push(w)}
const cases=[
 [6,[5,1,3,2],[508867,371191,6427,4027,313507,308527,13567,222151,381991,44371],[13,3,1,5,7,5,1,9,3,7],2],
 [3,[12,1,3,3,2],[177173,122789,134807,150929,237233,389117,185099,1005593,48623,216347],[10,8,6,10,0,4,4,2,0,2],3]
];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
for(let [q,base,starts,aps,budget] of cases){
 let S=null,R=null,P=null;
 for(let i=0;i<W.length;i++){
  let g=base.map((x,j)=>x+q*W[i][j%4]),a=[starts[i]];for(let x of g)a.push(a.at(-1)+2*x);
  let p=[];for(let n=a[0];n<=a.at(-1);n++)if(prime(n))p.push(n);
  if(p.join()!=a.join())throw Error("adjacency");
  let s=Array.from({length:g.length-3},(_,j)=>g.slice(j,j+4).reduce((a,b)=>a+b,0)).join(),r=a.map(v=>v%(2*q)).join(),t=[g];
  while(t.at(-1).length>1){let x=t.at(-1);t.push(x.slice(1).map((v,j)=>Math.abs(v-x[j])))}
  let pp=t.flat().map(x=>x%2).join();
  if(t.at(-1)[0]!=aps[i]||S!==null&&S!==s||R!==null&&R!==r||q%2==0&&P!==null&&P!==pp)throw Error("marks");
  S=s;R=r;P=pp;
 }
 let Q=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)Q.push(W.map(w=>w.slice(i,j).reduce((a,b)=>a+b,0)));
 let full=Array.from({length:10},(_,i)=>i),done=ids=>new Set(ids.map(i=>aps[i])).size<=1;
 function opt(ids,M){if(done(ids))return 0;let best=99;for(let j=0;j<Q.length;j++)if(!(M>>j&1)){let g=[0,1,2].map(v=>ids.filter(i=>Q[j][i]==v)).filter(a=>a.length);if(g.length>1)best=Math.min(best,1+Math.max(...g.map(a=>opt(a,M|1<<j))))}return best}
 let fixed=99;for(let m=0;m<1<<Q.length;m++){let groups=new Map();for(let i=0;i<10;i++){let key=Q.filter((_,j)=>m>>j&1).map(a=>a[i]).join(",");if(!groups.has(key))groups.set(key,[]);groups.get(key).push(i)}if([...groups.values()].every(done))fixed=Math.min(fixed,m.toString(2).replace(/0/g,"").length)}
 if(fixed!=budget||opt(full,0)!=budget)throw Error("budget");
}
```

Three archive mechanisms:
* [Six-edge parity erasure and matching resolvent, THM-2753](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/01-canon/theorems/THM-2753-six-edge-parity-erasure-and-three-matching-resolvent-restoration.md): the six mixed states are marked tetrahedral edges. The two span reads collide specifically on opposite edges 02 and 13, which form one perfect matching. The four doubled vertices are also retained, rather than conflating them with an edge orbit.
* [Four-tournament score-solid parity quotient](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/research/hardy-tournament-score-solids-four-state-parity-quotient.md): an actual parity quotient may isolate some types and collapse others; here the complete parity quotient collapses the whole mod-12 ten-point fiber while the two named pair sums recover its apex.
* [Chan–Pak exact path-cover profile composition](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/chanpak_symmetry_interfaces_20261115/COMPOSITION.md): arithmetic output symmetry can differ from physical automorphism. Here equal apex-cardinality does not imply the same read-bank budget; the named collision pairs are the essential data.

These are full actual prime witnesses for an interior integer overlap fiber. No statement about the leading prime-2 wall or uniform prime-run bounds follows.
