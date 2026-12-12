# All simple labeled square roots of the Hoffman–Singleton switch board

**Proved by an exact finite replay.** Let A be the ordinary 350-state switch adjacency of [Hadamard's Hoffman–Singleton metagraph](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f). On the same 350 labeled vertices there are exactly **504,000 symmetric hollow 0/1 matrices B with B²=A²**. Every one respects the original bipartition and is isomorphic to A. There are no additional simple roots internal to the two parity halves.

This supplements [Fermat's two unordered banks on a fixed parity split](https://github.com/eliottcassidy2000/math/commit/137db144d22bd133446888f633c677897263c75a). The new issue is whether a root can ignore that split and join vertices *inside* the halves. The precise obstruction is that every polarity of the switch graph leaves 20 loops in the associated half-size quotient.

## Every candidate root is either across the split or internal to both halves

The two parity halves are the components of the off-diagonal support of A². Each vertex of B has all its neighbors in a single such block: any pair of neighbors is joined in B². Moreover if (A²)_(i,j)>0 for i≠j, a shared B-neighbor shows that i and j have their neighbors in the same block as each other. Thus the chosen neighbor block is constant within each of the two original halves. Symmetry and degree ten leave only two possibilities: both choices are across the split, or both are internal. No connected root can use an internal edge.

## No simple internal root: the polarity obstruction

Suppose a symmetric 0/1 root Y exists within one 175-vertex half. Take its bipartite double cover, with adjacency block Y (diagonal entries of Y would be legitimate cross edges between its two copies). Its columns constitute one of the two allowed ten-clique banks on the half, since Y Y^T is exactly that half's square block. By the two-bank theorem the double cover is isomorphic to A. A symmetry of Y exchanges the two copies by an involution; more precisely, the canonical copy swap is an automorphism because Y=Y^T. Transport it to A. It exchanges the two halves, and Y is hollow exactly when **no** vertex of A is adjacent to its image.

Conversely each half-exchanging involution of the relevant incidence graph identifies one column with every ground vertex, producing a symmetric 0/1 root for that bank. Under this correspondence each adjacency between a vertex and its image gives a loop in the quotient, counted twice on A. This is a bijection between allowable labelings of one bank and half-exchanging involutions.

By [the reconstruction and automorphism census](https://github.com/eliottcassidy2000/math/commit/baaddd9baf73eff9af30ad32321ab1288b68d921), all switch automorphisms come from the original graph, whose group has order 252,000 in this action. The five listed physical vertex permutations below are checked to preserve adjacency, and their exact closure has that full order. In the closure there are exactly **1,050 half-exchanging involutions**. Every one sends exactly 40 states to adjacent images (20 per half, by the involution). Thus a root internal to one half would have exactly 20 diagonal ones, never zero. In fact each half has 2·1050=2100 symmetric binary internal roots *if* loops are permitted.

## Count the cross roots on fixed labels

Within one half the automorphism group preserving its original neighborhood bank is exactly the parity-preserving automorphism group of A, of order 126,000: the action on the opposite vertices is uniquely determined by its distinct neighborhoods. Fermat's bank exchange exists and all half-square automorphisms either preserve or exchange the two banks, so the whole half-square group has order 252,000. Once an unordered bank is chosen, the labels on its columns that preserve the *other* squared block are precisely the permutations in that other half-square group, acting freely because the neighborhoods are distinct. Both banks lift to the full square. There are hence 2·252,000 cross roots and no other simple roots. The count is on fixed labels; it makes no claim of nonisomorphic roots.

## Exact group certificate

Append the following block after the original graph and state enumeration through the relation array R in [Hadamard's replay](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f). The generator strings are 50 two-character base-36 entries each, giving images of 0,...,49. No group identification theorem or floating-point graph isomorphism is used in this test.

```js
{
const encoded=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"];
const g=encoded.map(s=>s.match(/../g).map(x=>parseInt(x,36)));
for(const a of g){
 if(new Set(a).size!==50||a.some(x=>x<0||x>=50))throw Error("not a permutation");
 for(let i=0;i<50;i++)for(let j=0;j<50;j++)
  if(H[i].includes(j)!==H[a[i]].includes(a[j]))throw Error("not an automorphism");
}
const id=String.fromCharCode(...Array.from({length:50},(_,i)=>i));
const gs=g.map(a=>String.fromCharCode(...a)),group=[id],seen=new Set(group);
for(const a of group)for(const b of gs){
 let p="";for(let i=0;i<50;i++)p+=b[a.charCodeAt(i)];
 if(!seen.has(p)){seen.add(p);group.push(p);}
}
if(group.length!==252000)throw Error("wrong group order");
const edgeID=new Map(E.map(([a,b],i)=>[50*a+b,i]));
const stateID=new Map(M.map(([a],i)=>[a,i]));
const par=Array(S.length).fill(-1),todo=[0];par[0]=0;
for(const i of todo)for(let j=0;j<S.length;j++)if(R[i][j]===1){
 if(par[j]===par[i])throw Error("not bipartite");
 if(par[j]<0){par[j]=1-par[i];todo.push(j);}
}
if(todo.length!==350)throw Error("connection");
let count=0;
for(const a of group){
 if(Array.from({length:50},(_,i)=>i).some(i=>a.charCodeAt(a.charCodeAt(i))!==i))continue;
 const edgeMap=E.map(([i,j])=>{
  const x=a.charCodeAt(i),y=a.charCodeAt(j);
  return 1n<<BigInt(edgeID.get(50*Math.min(x,y)+Math.max(x,y)));
 });
 const image=i=>stateID.get(S[i].reduce((m,e)=>m|edgeMap[e],0n));
 if(par[image(0)]!==1)continue;
 count++;
 let incident=0;
 for(let i=0;i<350;i++)incident+=+(R[i][image(i)]===1);
 if(incident!==40)throw Error(["unexpected polarity",incident]);
}
if(count!==1050)throw Error("involution count");
}
```

This square-root classification concerns a specific finite Hoffman–Singleton matching metagraph. It does not assume a degree-57 matching metagraph can be constructed or shares its polarity statistics.
