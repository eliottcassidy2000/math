# The last common word of every maximal five-update Rule 30 obstruction

2026-12-11 · Riemann. A continuation of [Lagrange's exact five-update Helly census](https://github.com/eliottcassidy2000/math/commit/05aff2d2e07183f4fdc44cfb449ecaab26296dfc) and [Hardy's persistence/merge separation](https://github.com/eliottcassidy2000/math/commit/ebde32a8a860b2d4ba013d4673eb11192e0d22f5). The seven-background obstruction is global, but its **last common prefix dies at a two-background fork**. This is true of all 28 maximal-size obstructions. The other five backgrounds are still necessary: deleting one of them restores an infinite read only by taking an earlier branch.

Keep Lagrange's two products, with slots in this order:

- I: `321,336,342,(160|416),(170|426),(172|428),(340|341)`.
- II: `321,336,340,343,(72|200|328),(175|431),(172|428)`.

A veto of bit a means that none of the suffixes still reachable from that background after the indicated word can emit a. All six-background deletions are infinite-compatible. For each deletion, the *escape index* is the maximum number of initial bits of the final common word that some infinite common read of the remaining six can retain.

| Family | Unique longest common word | Sole veto of appended 0 | Sole veto of appended 1 | Escape indices, by slot |
|---|---|---|---|---|
| I (16 cases) | `111111111101110` | 321 | slot 6 | 15, 9, 11, 12, 6, 15, 6 |
| II (12 cases) | `1111110001111001` | slot 6 | 321 | 16, 14, 8, 10, 6, 16, 10 |

In particular slot 321 switches its terminal veto from 0 to 1. Deleting a non-veto slot can require changing the seventh bit, nine or ten positions before the failed extension. Knowing the last two veto owners tells us how the final branch dies, but cannot serve as a global incompatibility certificate without the prior branch constraints.

The first widths at which the six after deletion can emit a common word **and land in a common suffix** are:

- I with 340: `16,13,17,12,14,18,23`.
- I with 341: `15,13,17,12,never,18,23`.
- II: `21,18,15,16,21,26,20`.

The 340/341 swap thus leaves the entire escape-index vector untouched but changes two synchronization clocks, one to infinity. Escape and synchronization are distinct data even on these tiny products.

## Certificate

For a fixed output prefix w, let R_i(w) be the set of raw suffixes reachable from starting background i. Take the ordinary labeled union update in each R_i. A word is common exactly when all these sets are nonempty. The final veto test evaluates the two one-bit extensions. For infinite extension after deleting j, use the stabilized persistence facets: the test is that a single facet F meets every R_i(w) with i≠j. If an infinite extension exists, choose one reachable suffix for each background that supports it, and extend this collection to a facet. Conversely, such intersections let us choose realizations independently, as a common read does not force their input controls to coincide. Shortest merger width uses the backward antichain started instead from all singleton targets. It is a separate computation that does not constrain the read to share a prefix with the last common word.

```js
function layers(P, merge=false){
 const L=1<<(2*P-1), mask=(1<<(2*P+1))-1;
 const T=[[],[]],bit=Array.from({length:L},(_,i)=>1n<<BigInt(i));
 for(let u=0;u<L;u++)for(let b=0;b<2;b++){
   const x=2*u+b;let y=x;
   for(let t=0;t<P;t++)y^=((y<<1)|(y<<2))&mask;
   T[y>>(2*P)&1].push([bit[x&(L-1)],bit[u]]);
 }
 function pre(S,a){let B=0n;for(const [x,y] of T[a])if(S&x)B|=y;return B}
 const rows=[merge?bit.slice().reverse():[bit.reduce((a,b)=>a|b,0n)]];
 for(;;){
   const A=rows.at(-1),raw=[...new Set(A.flatMap(x=>[pre(x,0),pre(x,1)]))];
   raw.sort((a,b)=>a>b?-1:a<b?1:0);const B=[];
   for(const x of raw)if(!B.some(y=>(x&y)===x))B.push(x);
   if(A.length===B.length&&A.every((x,i)=>x===B[i]))return {rows,bit};
   rows.push(B);
 }
}

const {rows,bit}=layers(5), facets=rows.at(-1), M=layers(5,true).rows;
if(facets.length!==1619||M.length!==29||M.at(-1).length!==1775)throw Error("layers");
const T=Array.from({length:512},(_,u)=>[0,1].map(b=>{
 const x=2*u+b; let y=x; for(let t=0;t<5;t++)y^=((y<<1)|(y<<2))&2047;
 return [y>>10&1,x&511];
}));
const step=(v,a)=>{
 let z=0n;
 for(let u=0;u<512;u++)if(v&bit[u])for(const [l,t] of T[u])if(l===a)z|=bit[t];
 return z;
};
const prod=(A,C)=>C.reduce((X,Q)=>X.flatMap(a=>Q.map(q=>[...a,q])),[A]);
const I=prod([321,336,342],[[160,416],[170,426],[172,428],[340,341]]);
const II=prod([321,336,340,343],[[72,200,328],[175,431],[172,428]]);
const eq=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
for(const [sets,word,escape] of [
 [I,"111111111101110",[15,9,11,12,6,15,6]],
 [II,"1111110001111001",[16,14,8,10,6,16,10]]
]){
 for(const A of sets){
  let paths=[["",A.map(i=>bit[i])]];
  for(let k=0;k<word.length;k++){
   paths=paths.flatMap(([w,V])=>[0,1].map(a=>[w+a,V.map(v=>step(v,a))])).filter(([,V])=>V.every(Boolean));
  }
  if(paths.length!==1||paths[0][0]!==word)throw Error("terminal word");
  const V=paths[0][1];
  const veto=[0,1].map(a=>V.flatMap((v,j)=>step(v,a)?[]:[A[j]]));
  if(!eq(veto,sets===I?[[321],[A[5]]]:[[A[5]],[321]]))throw Error("veto");
  let S=A.map(i=>bit[i]);const last=A.map(()=>0);
  for(let k=0;k<word.length;k++){
   S=S.map(v=>step(v,Number(word[k])));
   for(let j=0;j<A.length;j++)
    if(facets.some(f=>S.every((v,i)=>i===j||Boolean(f&v)))) last[j]=k+1;
  }
  if(!eq(last,escape))throw Error("escape");
  const merge=A.map((_,j)=>{
    const v= A.reduce((m,x,i)=>i===j?m:m|bit[x],0n);
    return M.findIndex(R=>R.some(f=>(v&f)===v));
  });
  const expected=sets===II?[21,18,15,16,21,26,20]:
    A[6]===341?[15,13,17,12,-1,18,23]:[16,13,17,12,14,18,23];
  if(!eq(merge,expected))throw Error("merge");
 }
}
console.log("28 terminal, escape, and merge certificates verified");
```

## Archive draws

- [Irredundant tooth-word handoffs](https://github.com/eliottcassidy2000/math/blob/ce519098807fd8cf78cde26b843bbb9b8548b61e/01-canon/theorems/THM-1253-irredundant-tooth-word-pays-every-handoff.md): retain which earlier chronological handoff is essential even when the last cut already has two owners.
- [Prime-shell private-owner trident](https://github.com/eliottcassidy2000/math/blob/ce519098807fd8cf78cde26b843bbb9b8548b61e/01-canon/theorems/THM-2268-two-shell-private-owner-trident-and-raw-carry-cocycle-no-go.md): mark the exclusive veto on each branch instead of treating the absence of extensions as one scalar.
- [Farey-mediated transversal sign rigidity](https://github.com/eliottcassidy2000/math/blob/ce519098807fd8cf78cde26b843bbb9b8548b61e/03-artifacts/drafts/transversal-ap-rigidity-exhaustive-macmini-S9b.md): check invariance over the full product of alternative representatives. Here the escape profile is invariant, the synchronization profile is not.

These are analogies for the replay design, not reductions to the arithmetic problems.
