# Erdős 151: a fresh receiver has a cycle-rank price and a one/two-word decoder

2026-12-22. Restricted degree-nine triangle-NAE selector problem, **not** a proof of unrestricted Erdős 151. The starting point is [Hadamard's isolated-high-triangle fresh receiver](https://github.com/eliottcassidy2000/math/blob/1253b711fd0b1e7e4fcd51c4084406131b752765/research/hadamard-erdos151-isolated-high-triangle-full-singleton-fresh-receiver.md). His four eight-site source charts have 88 frozen singleton inputs. Each has four candidate next receivers and the exact forbidden set of up to three words. The actual exterior supplies a nonempty bank at a fresh receiver. The purpose here is to classify the reduced link and its **full** legal spoke assignments, not merely count forbidden words.

## Structural lemma

Let L be a triangle-free graph with edge labels c in {0,1}. A legal assignment of spoke bits x satisfies x_u=x_v=c_uv never. Each edge gives the two implication arcs (u,c)->(v,1-c) and (v,c)->(u,1-c); the implication graph is a subgraph of the bipartite double cover (all arcs flip the bit). In a satisfiable formula, a coordinate is forced to b exactly when (v,1-b) reaches (v,b).

If L is bipartite, the two opposite proper colorings lie in its bank. If L is a pseudoforest on at most eight vertices, it has at most one odd cycle, of length five or seven. Every tree component admits both proper phases. On the odd cycle, every coordinate is unforced unless the edge labels alternate EXCEPT at that coordinate, where the two incident labels agree. To see necessity, test the odd-cycle assignment obtained by alternating around all edges but one, for each choice of the exceptional edge. For a given starting bit, all these choices fail precisely when the successive frozen labels have that one defect. Sufficiency follows by implication propagation around the cycle. Thus either no coordinate is forced or exactly one cycle coordinate is forced. Every tree can be extended from any root bit by alternating; consequently frozen coordinates on attached trees propagate from that unique cycle root only when the edge label equals the forced parent. Each forced child has the opposite value. No other tree or cycle vertex can be forced.

In particular, in an eight-site pseudoforest, the set of forced coordinates is a subtree of at most four vertices, since the odd cycle occupies at least five. Two independent forced vertices of opposite signs need distance at least three in that tree. An independent set of three forced vertices in a tree on four vertices must be the three leaves of a star and has a common sign. Four independent forced vertices are impossible.

## Transfer census

For each of the 352 source-position/sign cases, take the forbidden set B as recorded by the actual source-lift test. Quotient ONLY by permutation of its named coordinates and a simultaneous global color complement. There are eight orbits. Below, the words are decimal encodings with the first listed port as least significant bit; `#source` counts source signs and receiver positions, not different physical graphs. All 352 sets fix at least one coordinate, and 328 fix both a 0 and a 1. Therefore a bipartite reduced receiver repairs every source.

Rebuild all 1,897 ordinary triangle-free nine-site types by adding an independent neighborhood; retain 75 hostile full links with maximum degree four and minimum cut defect at least two. Include all 653 named roots of degree two, three or four (the named-root census deliberately includes equivalent roots of one representative). Delete the root, enumerate frozen signs of the remaining eight-site link, and discard empty banks, since there is an actual frozen exterior assignment. There are 764,352 signs, 1,510 empty. For each orbit of B, match a nonempty projected bank contained in B under some port permutation/global complement. The cycle rank is that of the eight-site REDUCED link (isolated padding does not affect it).

| ports | representative bad B | #source | named compatible roots | type-local projected banks | signed cases | least reduced edges | min cycle rank |
|---:|---|---:|---:|---:|---:|---:|---:|
|4|10|56|9|18|248|10|3|
|3|4|112|147|366|8890|9|2|
|2|1|16|221|442|11592|8|1|
|3|4,6|64|279|1274|21432|8|1|
|4|9,10|32|12|26|272|10|3|
|4|1,5|24|45|242|1986|9|2|
|3|2,4,6|24|311|2930|34462|7|1|
|4|1,5,9|24|47|328|2096|8|1|

These are counts of each signed root once per bad orbit, not counts of matching bijections. A single root may appear in several rows. The table proves that 224 of the 352 source-position cases are repaired by every nonempty pseudoforest receiver, and 88 (the first and fifth rows) force cycle rank at least three. These statements are local to the selected actually fresh receiver; not every position must be fresh. The pseudoforest exclusion also has a direct proof for the singleton three/four-port words: those fix three independent mixed-sign or four independent coordinates, contrary to the structural lemma. Four-port two-word exchange (9,10) fixes opposite bits and leaves its other two ports of opposite signs; testing the residual unicyclic possibilities also blocks it. The full atlas supplies the sharper rank-three bound.

## The full-word decoder

For the balanced four-port singleton B, ALL 248 surviving signed cases have exactly ONE legal assignment of the eight spokes. This goes beyond a singleton port projection. The nine named roots come from only four ordinary link types; every one has a degree-four port and all eight reduced sites nonisolated in the full link. For the balanced two-word exchange B={9,10}, the 272 signed cases split 248 singleton full assignments and 24 two-assignment banks. In every two-assignment bank the two full eight-bit assignments differ in SIX coordinates. They exchange two ports and all four nonports, leaving only two spokes fixed. Three ordinary rooted representatives carry these 24 signs, in groups 4,12,8.

Thus at 88/352 positions the next fresh receiver, if it fails too, again behaves as a rigid full word or a single six-spoke switch; the expensive bank cannot hide many unrestricted exterior choices. This gives a concrete finite propagation target: rather than re-running the entire high-triangle atlas, carry the unique receiver assignment or six-spoke switch through one more physical deletion, retaining the actual root correspondence. It does not prove that the next edge is fresh or that repeated propagation terminates.

## Archive dictionary

- [October frieze/Collatz first-reset-2 chart](https://github.com/eliottcassidy2000/math/blob/776c27101885322b740d063094e141b6bb551e24/05-knowledge/results/frieze_collatz_reset2_20261007.md): the terminal Q is essential for decoding the actual arithmetic word; analogously a port projection cannot be treated as the full spoke word. The new 248+24 calculation is an explicit decoder, not a formal chart change.
- [August noncrossing half-Kempe atlas THM-4113](https://github.com/eliottcassidy2000/math/blob/776c27101885322b740d063094e141b6bb551e24/01-canon/theorems/THM-4113-maximal-noncrossing-half-kempe-atlas.md): a rooted complementary region retains the true alternating chain endpoint. Here the odd-cycle defect is the root of forced-bit propagation, and six flipped spokes are a named switch, not a free choice of six coordinates.
- [Critical Habiro conductor prefix](https://github.com/eliottcassidy2000/math/blob/776c27101885322b740d063094e141b6bb551e24/05-knowledge/results/habiro_critical_conductor_prefix_20261210.md): two negative sites improve rank only in distinct named critical bundles. Likewise 328 source cases require opposite named frozen bits, not merely a certain total count of pinned coordinates.

The source link enumeration follows [Shannon's complete nine-site atlas](https://github.com/eliottcassidy2000/math/blob/8c22151a903336b235e9d146393eb674f7cd211b/research/shannon-erdos151-nine-site-six-frozen-cores-and-movable-banks.md), and the forbidden input is independently regenerated from Hadamard's four chart masks. The replay below needs no external libraries.

```js
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(y=>[x,...y])):[[]];
const ps=[[],[],perm([0,1]),perm([0,1,2]),perm([0,1,2,3])];
function orbit(S,n){
 let R=new Set;
 for(let p of ps[n])for(let c of [0,(1<<n)-1])
  R.add(S.map(x=>p.reduce((v,i,j)=>v|((x>>i&1)<<j),0)^c).sort((a,b)=>a-b).join(","));
 return [...R];
}
let types=new Map;
for(let A of [[2,9,9,14],[6,9,9,14],[9,9,10,14],[9,9,14,14]]){
 let E=[[4,5],[4,6]];
 for(let u=0;u<4;u++)for(let v=0;v<4;v++)if(A[u]>>v&1)E.push([u,v+4]);
 for(let c=0;c<1<<E.length;c++){
  let X=[];
  for(let x=0;x<256;x++)if(E.every(([u,v],i)=>!((x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1))))X.push(x);
  let Q=[...new Set(X.map(x=>x&15))];
  if(Q.length!==1||pop(Q[0])!==2)continue;
  if(X.length!==1)throw Error("source not pinned");
  let q=Q[0];
  for(let h of [4,5,6,7]){
   let P=E.filter(e=>e.includes(h)).map(([u,v])=>u===h?v:u),B=[];
   for(let w=0;w<1<<P.length;w++){
    let ok=false;
    for(let x=0;x<256&&!ok;x++){
     if(x>>h&1||(x&15)===q)continue;
     if(E.some(([u,v],i)=>u!==h&&v!==h&&(x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1)))continue;
     for(let k=0;k<2;k++)if(P.every((v,j)=>(x>>v&1)!==k||(w>>j&1)!==k))ok=true;
    }
    if(!ok)B.push(w);
   }
   let n=P.length,O=orbit(B,n).sort(),key=n+":"+O[0];
   if(!types.has(key))types.set(key,{key,n,B,source:0,roots:0,profiles:0,signs:0,edges:99,ranks:{},full:{},dx:{},O:O.map(o=>o.split(",").reduce((m,x)=>m|1<<+x,0))});
   types.get(key).source++;
  }
 }
}
function canon(A){
 let n=A.length,col=A.map(pop);
 for(;;){
  let tags=A.map((s,i)=>col[i]+"|"+A.map((_,j)=>j).filter(j=>s>>j&1).map(j=>col[j]).sort((a,b)=>a-b).join(",")),names=[...new Set(tags)].sort(),C=tags.map(t=>names.indexOf(t));
  if(new Set(C).size===new Set(col).size){col=C;break}col=C;
 }
 let groups=Array.from({length:Math.max(...col)+1},(_,k)=>A.map((_,i)=>i).filter(i=>col[i]===k)),p=groups.flat(),ends=[],z=0,best=null;
 for(let g of groups){z+=g.length;ends.push(z)}
 function step(i,g){if(i===n){let b=0;for(let j=0;j<n;j++)for(let k=j+1;k<n;k++)b=b*2+(A[p[j]]>>p[k]&1);if(best===null||b<best)best=b;return}if(i===ends[g])g++;
 for(let j=i;j<ends[g];j++){[p[i],p[j]]=[p[j],p[i]];step(i+1,g);[p[i],p[j]]=[p[j],p[i]]}}
 if(A.every(s=>s===0))return 0;step(0,0);return best;
}
function cutdef(A){let n=A.length,m=A.reduce((r,x)=>r+pop(x),0)/2,max=0;for(let s=0;s<1<<(n-1);s++){let cut=0;for(let i=0;i<n;i++)if(s>>i&1)cut+=pop(A[i]&~s);max=Math.max(max,cut);if(max>=m-1)return m-max}return m-max}
function comps(A){let n=A.length,seen=0,c=0;for(let i=0;i<n;i++)if(!(seen>>i&1)){c++;let q=1<<i;while(q&~seen){let j=31-Math.clz32(q&~seen);seen|=1<<j;q|=A[j]}}return c}
let L=[[]];
for(let n=0;n<9;n++){
 let M=new Map;
 for(let A of L)for(let s=0;s<1<<n;s++){
  if(A.some((a,i)=>(s>>i&1)&&(a&s)))continue;
  let B=A.map((a,i)=>a|((s>>i&1)<<n)).concat(s),key=canon(B);
  if(!M.has(key))M.set(key,B);
 }
 L=[...M.values()];
}
let H=L.filter(A=>A.every(a=>pop(a)<=4)&&cutdef(A)>=2);
if(L.length!==1897||H.length!==75)throw Error("atlas mismatch");
let all=0,total=0,empty=0;
for(let i=0;i<H.length;i++)for(let rt=0;rt<9;rt++){
 let A=H[i],P=[];for(let j=0;j<9;j++)if(A[rt]>>j&1)P.push(j);
 let d=P.length;if(d<2||d>4)continue;all++;
 let V=Array.from({length:9},(_,j)=>j).filter(j=>j!==rt),P8=P.map(j=>V.indexOf(j)),E=[];
 for(let j=0;j<8;j++)for(let k=j+1;k<8;k++)if(A[V[j]]>>V[k]&1)E.push([j,k]);
 let B=Array(8).fill(0);for(let [j,k] of E){B[j]|=1<<k;B[k]|=1<<j}let ex=E.length-8+comps(B);
 let filters=E.map(([j,k])=>[0,1].map(c=>{let m=0n;for(let x=0;x<256;x++)if((x>>j&1)!==c||(x>>k&1)!==c)m|=1n<<BigInt(x);return m}));
 let blocks=Array(1<<d).fill(0n);for(let x=0;x<256;x++){let p=P8.reduce((s,j,k)=>s|((x>>j&1)<<k),0);blocks[p]|=1n<<BigInt(x)}
 let local=[...types.values()].filter(t=>t.n===d).map(t=>({t,Q:new Set,sg:0}));
 function go(j,m){
  if(j===E.length){total++;if(!m){empty++;return}
   let q=0;for(let p=0;p<blocks.length;p++)if(m&blocks[p])q|=1<<p;
   for(let a of local)if(a.t.O.some(o=>(q&~o)===0)){
    a.Q.add(q);a.sg++;
    let X=[];for(let x=0;x<256;x++)if(m>>BigInt(x)&1n)X.push(x);
    let f=X.length;a.t.full[f]=(a.t.full[f]||0)+1;
    if(f===2){let dx=pop(X[0]^X[1]);a.t.dx[dx]=(a.t.dx[dx]||0)+1}
   }
   return;
  }
  go(j+1,m&filters[j][0]);go(j+1,m&filters[j][1]);
 }
 go(0,(1n<<256n)-1n);
 for(let {t,Q,sg} of local)if(sg){t.roots++;t.profiles+=Q.size;t.signs+=sg;t.edges=Math.min(t.edges,E.length);t.ranks[ex]=(t.ranks[ex]||0)+1}
}
console.log({all,total,empty});
for(let t of types.values())console.log({...t,O:undefined});
```
