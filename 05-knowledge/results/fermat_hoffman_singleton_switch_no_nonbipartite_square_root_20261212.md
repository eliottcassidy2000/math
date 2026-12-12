# All simple square roots of the Hoffman–Singleton switch square are bipartite

Let A be the adjacency of the 350-state Hoffman–Singleton switch. Its square has two connected blocks of size 175. The [two-bank classification](https://github.com/eliottcassidy2000/math/commit/137db144d22bd133446888f633c677897263c75a) described roots respecting the bipartition. Here we close the other case: **every simple graph adjacency Y with Y²=A² is bipartite and isomorphic to A.** There is still labeled ambiguity, since the two banks give different matrices on the same labels.

More precisely, on either 175-vertex block B there are exactly **2,100 symmetric binary factors Z with Z²=B when diagonal ones are allowed**. All of them have exactly **20 diagonal ones**. In particular, none is the adjacency matrix of a simple graph.

## 1. A symmetric factor gives a parity-swapping involution

For symmetric binary Z with Z²=B, regard its row-column incidence as a bipartite graph on two labeled copies of the 175 points. This incidence graph has rows and columns of degree ten. Its row Gram is B. Each unordered neighborhood bank must therefore be one of the two banks already classified. Both banks are isomorphic to the physical switch graph, so this incidence graph is isomorphic to A.

The involution taking each point to its copy on the opposite side is an automorphism of this bipartite graph, exactly because Z is symmetric. A point is adjacent to its opposite copy precisely when it has a diagonal one in Z. Hence the number of diagonal ones equals the number of adjacent pairs exchanged by this parity-swapping involution. Count each pair from one side only.

Conversely, fix the physical bank and assign each opposite state to the point given by an involution that swaps the two sides. The assigned columns make a symmetric factor of B. Distinct involutions give distinct assignments and distinct matrices, because the opposite states have distinct neighborhoods. The other bank is carried to this bank by the explicit automorphism of the ground graph from the previous note. Conjugating factors by that permutation gives the same counts in the other bank and preserves the diagonal count.

## 2. The adjacent-pair count is exactly twenty

By [Hardy's full switch reconstruction](https://github.com/eliottcassidy2000/math/commit/baaddd9baf73eff9af30ad32321ab1288b68d921), the switch automorphisms are exactly those induced by automorphisms of the 50-vertex Hoffman–Singleton graph. The state action is faithful: any automorphism acting trivially on states fixes the recovered physical edges and therefore fixes the original vertices.

The exact search below enumerates all physical automorphisms of order at most two. It finds the following:

| Fixed physical vertices | Acts on the two switch halves | Number | Adjacent exchanged pairs |
| --- | --- | ---: | ---: |
| 50 | preserves | 1 | not applicable |
| 10 | preserves | 525 | not applicable |
| 6 | swaps | 1,050 | 20 each |

The check uses individualization and equitable color refinement on two copies of the 50-vertex graph. Color signatures are assigned jointly, so corresponding color classes must have equal sizes. At a branch, once x is sent to y, the branch also sends y to x; any involution extending the current constraints is in one of those branches. At a discrete leaf the adjacency and involution conditions are checked directly. Each non-rejected branch partitions the possible maps by the image of one vertex, so the census has no duplicates. It is then evaluated on the entire switch state set, with no inference from fixed physical vertex count alone.

Hence precisely 1,050 factors have either bank, and each has 20 diagonal ones. Even the best choice cannot remove any of the 20 without altering the square.

## 3. No disconnected alternative

For any connected component of a simple graph with an edge, its even-walk relation is connected if the component is nonbipartite, and has exactly its two parity components if it is bipartite. A² records this relation by connectivity of its positive off-diagonal entries (repeated two-step walks); its diagonal also prevents isolated vertices in any root. Therefore a root with this square either is connected bipartite with the given split, or has two nonbipartite components with the two specified 175-vertex squared blocks. The second case would need zero-diagonal symmetric factors on those blocks and is impossible. The first is isomorphic to A by the two-bank classification.

The exact distinction for the matrix dictionary: two-step data erase a choice of neighborhood bank, but do not erase the isomorphism class of the simple one-step graph. This is an exact degree-seven test, not a theorem about the existence of saturated degree-57 switches.

## 4. Exact counts on the fixed 350 labels

[Hafner, Theorem 4.1](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/JACO/Volume18_1/np3862514r41w675.fulltext.pdf#page=6) gives 252,000 automorphisms of the physical graph, hence of the switch by the reconstruction. Exactly half preserve the switch's two sides, since a side-swapping involution exists. Their action on one side is faithful (opposite neighborhoods are distinct), and their image is the subgroup preserving the original bank. The bank-exchange permutation gives index two for this subgroup in the automorphism group of either squared block. Thus either squared block has 252,000 automorphisms.

For either of the two banks, after one valid assignment to the opposite labels, all other valid assignments are exactly the column permutations preserving the opposite squared block. This gives **504,000 simple square-root matrices on the fixed labels**, all in one graph isomorphism class. If diagonal ones are allowed, a root crossing the two blocks still has zero diagonal, while a root confined to them chooses one symmetric factor independently for each block. The latter gives **4,410,000 additional roots**, each with 40 diagonal ones, for **4,914,000** symmetric binary square-root matrices in all. Connectedness of each squared block rules out mixing the crossing and confined cases.

## Replay

Append this block to [Hadamard's pentagon/pentagram construction](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f) immediately after the definitions through R, before `const P=Array(7)`.
```js
{
const ep=Array.from({length:50},()=>Array(50).fill(-1));
E.forEach(([a,b],i)=>{ep[a][b]=ep[b][a]=i});
const code=m=>m.reduce((s,e)=>s|(1n<<BigInt(e)),0n);
const index=new Map(S.map((m,i)=>[code(m),i]));
const parity=Array(350).fill(-1), queue=[0];parity[0]=0;
for(const i of queue)for(let j=0;j<350;j++)if(R[i][j]===1){
  if(parity[j]===parity[i])throw Error("bipartition");
  if(parity[j]<0){parity[j]=1-parity[i];queue.push(j);}
}
if(queue.length!==350)throw Error("connected");
const range=Array.from({length:50},(_,i)=>i);
let nodes=0;const bins=new Map();
function rec(a,b) {
  nodes++;
  while(true){
    const F=[[],[]], dict=new Map();
    for(let h=0;h<2;h++){
      const c=h?b:a;
      for(let i=0;i<50;i++){
        const key=[c[i],...H[i].map(j=>c[j]).sort((x,y)=>x-y)].join(",");
        if(!dict.has(key))dict.set(key,dict.size);
        (F[h][dict.get(key)]??=[]).push(i);
      }
    }
    const [U,V]=F;
    if(U.length!==V.length||U.some((u,i)=>!V[i]||u.length!==V[i].length))return;
    const prev=new Set(a).size;
    a=Array(50);b=Array(50);
    for(let i=0;i<dict.size;i++){
      U[i].forEach(x=>a[x]=i);V[i].forEach(x=>b[x]=i);
    }
    if(dict.size===50){
      const p=range.map(i=>V[a[i]][0]);
      if(p.some((j,i)=>p[j]!==i||H[i].some(k=>!H[j].includes(p[k]))))return;
      const q=E.map(([i,j])=>ep[p[i]][p[j]]);
      const f=i=>index.get(code(S[i].map(e=>q[e])));
      if(S.some((_,i)=>f(i)===undefined))throw Error("state action");
      const flip=Number(parity[f(0)]!==parity[0]);
      const abs=flip ? S.filter((_,i)=>parity[i]===0&&R[i][f(i)]===1).length : 0;
      const k=[p.filter((j,i)=>j===i).length,flip,abs].join(",");
      bins.set(k,(bins.get(k)??0)+1);
      return;
    }
    if(dict.size!==prev)continue;
    const cell=U.reduce((k,u,i)=>u.length>1&&(k<0||u.length<U[k].length)?i:k,-1);
    const x=U[cell][0];
    for(const y of V[cell]){
      if(a[y]!==b[x])continue;
      const aa=a.slice(),bb=b.slice();
      aa[x]=bb[y]=dict.size;
      if(x!==y)aa[y]=bb[x]=dict.size+1;
      rec(aa,bb);
    }
    return;
  }
}
rec(range.map(()=>0),range.map(()=>0));
if(nodes!==10463||bins.size!==3||bins.get("50,0,0")!==1||
   bins.get("10,0,0")!==525||bins.get("6,1,20")!==1050)
  throw Error("involution census");
}
```
