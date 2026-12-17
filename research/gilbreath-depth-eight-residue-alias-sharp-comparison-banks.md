# Sharp comparison read budgets for the virtual depth-eight wall

In [the full residue alias census](https://github.com/eliottcassidy2000/abstract-structures/blob/dff1056db08649d6902c693d22423b9e51ba1d6f/research/gilbreath-virtual-wall-full-residue-alias-sharp-depth-eight.md), both boards prepend the virtual gap 1, have equal span, and the first seven wall heights are exactly 1. One eighth height is 1 and the other's is greater than 1. Retain that model and suppose that the span and every cell residue mod q have already been read. Ask how many extra **binary comparisons** separate clean from rival. A comparison at (r,c) asks whether the right parent is strictly smaller than the left; ties answer no. Index the initial row consisting of 1 and the eight even gaps as row 0 and the virtual gap as column 0.

| q | Individually admissible pairs | Common-wheel pairs | Unique minimum fixed comparison bank |
|--:|--:|--:|:--|
| 16 | 276 | 270 | 0,5 · 0,6 · 1,5 · 2,3 · 2,4 · 3,3 |
| 32 | 19 | 19 | 0,6 · 2,4 |
| 64 | 1 | 1 | 0,6 |

The fixed bank is chosen before seeing the residue report. Importantly, **the same banks are sharp even with the stronger common-wheel condition**: all singleton witness pairs in the table below survive the common wheel. Two different offset templates still need not both be consecutive prime windows.

After the residue report and span are given, a bank can depend on that data. With individually admissible hypotheses, 103 of the 114 mixed mod-16 report classes need just one comparison, nine need two, and two need three, allowing feedback. At mod 32, each of the 19 mixed reports has exactly one candidate pair and needs just **one** class-dependent comparison. Mod 64 also needs one; mod 128 needs none in this model. Thus at mod 16 the fixed 6 falls to 3, and at mod 32 fixed 2 falls to 1.

## Why an off-wall comparison is necessary

The mod-64 pair has its only comparison difference at (0,6): the comparison is 34 versus either 66 or 2. The two distances from 34 are both 32. That fold exactly merges the right edges of the first seven even gaps, without proving that their final aperture has the same status. It also shows why comparison bits restricted to the left wall cannot finish the task. The same principle underlies [the marked seam distinction](https://github.com/eliottcassidy2000/math/blob/855eaae526e18999f91108fa1dc63f0fc629ce77/research/gilbreath-first-crossing-gluing-cap-three-counterexamples.md): the address of an equality is not the address of an earlier branch choice.

For any depth in this model, **all** fold comparisons plus equal span and equal certified prefix wall heights suffice. Induct on the first gap that differs. Its prior even-gap prefix is identical, so the new gap is processed by the same center at every fold of its right edge. If the comparison bits all agree, every fold is affine with the same slope ±1, including ties under the stated convention. The two distinct gaps cannot have identical output there. Before the final depth, however, the output is 0 or 2 in each board because its previous wall and current wall are both 1. At modulus at least 4 those outputs must be equal. Thus no prefix gap can differ, and then equal span forces the final gap to agree as well. This proof applies to full **cellwise** residue aliases, not to reading only the source word modulo q.

## Short optimality certificates

For mod 16, each coordinate in the bank has a witness pair which disagrees at **only that coordinate**. The same phenomenon gives the two mod-32 coordinates and the one mod-64 coordinate. Here are the mod-16 witnesses (omit the initial 1):

| Address | Clean | Rival |
|:--|:--|:--|
| (0,5) | 2,4,6,2,10,18,20,40 | 2,4,6,2,10,2,4,72 |
| (0,6) | 2,4,6,2,12,16,24,44 | 2,4,6,2,12,16,8,60 |
| (2,4) | 2,4,6,2,12,36,34,74 | 2,4,6,2,12,36,18,90 |
| (3,3) | 2,4,8,12,4,24,72,180 | 2,4,8,12,4,24,56,196 |
| (1,5) | 2,4,8,16,14,6,22,54 | 2,4,8,16,14,6,6,70 |
| (2,3) | 2,4,8,16,32,64,14,94 | 2,4,8,16,32,48,30,94 |

A different simple lower bound applies once the mod-16 report is known. In the span-462 report the clean word (2,4,8,16,32,64,120,216) has rivals differing from it at each of (0,6), (2,3), and (2,4) alone, respectively. The all-clean-answer branch must read all three; adaptivity cannot help on that branch.

## Exact replay

Generate clean prefixes by pulling the legal even driver 0 or 2 back through the right-edge folds, as in the source census. Use one common equality key for span and the residues of all the cells. For the separate-wheel masks keep every matched pair; for the union-wheel masks also check the union of the two offset sets. (There are at most 18 offsets, so primes through 17 suffice for the union.) Minimal masks are the clauses in a hitting problem; singleton masks force their comparisons and hit every other mask. For adaptive reads group the actual candidate words by report, then recursively split an at-most-eight-element candidate set into the two answers. A leaf is terminal exactly when all remaining words have the same clean/rival label.

```js
const R=(G)=>{const a=[G];while(a.at(-1).length>1){const b=a.at(-1);a.push(b.slice(1).map((x,i)=>Math.abs(x-b[i])));}return a;};
const ok=S=>[3,5,7].every(p=>p>S.length||new Set(S.map(x=>x%p)).size<p);
const add=(G)=>{let C=[0,2];const q=G.length?R(G):[];for(const a of q.slice().reverse()){let u=a.at(-1);C=[...new Set(C.flatMap(x=>[u+x,u-x]).filter(y=>y>=0))];}return C.filter(x=>x>0&&x%2===0).sort((a,b)=>a-b);};

function certify(d,q){
 const bank=Array.from({length:d+1},()=>[]);const gen=(G,S)=>{bank[G.length].push([G,S]);if(G.length===d)return;for(const g of add(G)){let t=[...S,S.at(-1)+g];if(ok(t))gen([...G,g],t)}};gen([],[0]);
 const canon=x=>x.map(v=>v%q).join(), good=bank[d],B=bank[d-1],A=new Map();
 for(const [G,S] of good){let L=S.at(-1),k=L+':'+canon(G);if(!A.has(k))A.set(k,[]);A.get(k).push([G,S,R([1,...G])]);}
 const spans=[...new Set(good.map(g=>g[1].at(-1)))],U=new Map(),I=new Map(),n0={i:0,u:0},meta=new Map(),proof=new Map();
 const reg=(m,k)=>m.set(k,(m.get(k)||0)+1);
 for(const [G,S] of B){const pre=canon(G);for(const L of spans){const g=L-S.at(-1);if(g<=0)continue;const e=A.get(L+':'+pre+','+(g%q));if(!e)continue;const S1=[...S,L];if(!ok(S1))continue;const T=R([1,...G,g]);if(T.at(-1)[0]===1)continue;
 for(const [H,F,V] of e){let exact=true,mask=0n,p=0;for(let i=0;i<V.length&&exact;i++){for(let j=0;j<V[i].length;j++){if((T[i][j]-V[i][j])%q){exact=false;break;}if(j+1<V[i].length){if((T[i][j+1]<T[i][j])!==(V[i][j+1]<V[i][j]))mask|=1n<<BigInt(p);meta.set(p,[i,j]);p++;}}}
 if(!exact)continue;n0.i++;reg(I,mask);const O=[...new Set(F.concat(S1))];if([3,5,7,11,13,17].every(p=>p>O.length||new Set(O.map(z=>z%p)).size<p)){n0.u++;reg(U,mask);if(!proof.has(mask))proof.set(mask,[H,[...G,g]]);}
 }
 }}
 function solve(m){const keys=[...m.keys()];const pop=x=>{let n=0;while(x){n++;x&=x-1n}return n};const ids=x=>[...meta.keys()].filter(i=>(x>>BigInt(i))&1n).map(i=>meta.get(i));const ks=keys.sort((a,b)=>pop(a)-pop(b)).filter((a,i,o)=>!o.slice(0,i).some(b=>(a&b)===b));let opt=Infinity,bs=new Set(),visited=new Set();function search(p){if(visited.has(p))return;visited.add(p);const b=pop(p);if(b>opt)return;const e=ks.find(k=>(k&p)===0n);if(e===undefined){if(b<opt){opt=b;bs.clear()}bs.add(p);return}let x=e;while(x){const bit=x&-x;x^=bit;search(p|bit);}}search(0n);return {types:keys.length,critical:ks.map(k=>ids(k)),opt,banks:[...bs].map(ids),samples:ks.map(k=>proof.get(k))};}
 return {q,n0,individual:solve(I),union:solve(U)};
}

console.log([16,32,64].map(q=>certify(8,q)));
```

To replay the adaptive counts with the same generator, insert the following changes. The recurrence is the same first-divergence distinction as in the [Ferrers contact queries](https://github.com/eliottcassidy2000/math/blob/ddb9b8223e0844638053fad8ccd1dd0b6f04b1fc/research/mondrian-ferrers-path-fixed-banks-and-four-read-width-tree.md), but the two chart families are not identified.

```js

function bucketEval(entries){
 const A=entries.map(([V,l])=>[V.flatMap(r=>r.slice(1).map((v,j)=>+(v<r[j]))),l]), count=A[0][0].length,m=(1<<A.length)-1;
 let L=A.reduce((z,[v,b],i)=>z|(b<<i),0), queries=Array.from({length:count},(_,j)=>A.reduce((z,[v],i)=>z|(v[j]<<i),0));
 const cs=new Map;function f(x){if((x&L)===0||(x&L)===x)return 0;if(cs.has(x))return cs.get(x);let n=Infinity;for(const p of queries){let y=x&p,z=x&~p;if(y&&z)n=Math.min(n,1+Math.max(f(y),f(z)));}cs.set(x,n);return n;}
 return f(m);
}
```

Inside the pair loop immediately after the exact-match check, key a map by `L+':'+V.flat().map(x=>x%q).join()`; store `[V,0]` keyed by `H.join()` and `[T,1]` keyed by `[...G,g].join()` in that bucket. Pass each map's values to `bucketEval`.
