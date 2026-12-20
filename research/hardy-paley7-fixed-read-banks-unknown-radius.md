# Paley(7) fixed read banks: knowing the error count versus only an upper bound

The corrupted labelled tournament is visible, and a query reads one original arc. Extend [Gauss's exact-four and exact-five census](https://github.com/eliottcassidy2000/math/blob/f187d53bccde4521a2859667da3072e186ac154e/research/gauss-paley7-radius-four-five-adaptive-versus-fixed.md). A fixed bank is universal, chosen independently of the corrupted tournament. One can then decode from the read answers and the corrupted board. No statement here is about the adaptive menu.

| Promise on arc flips | Clean reads | One announced read erasure | One wrong read |
|---|---:|---:|---:|
| Exactly r, for any 3≤r≤18 | 9 | 10 | 14 |
| At most 3 | 9 | 10 | 14 |
| At most 4 | 10 | 12 | 15 |
| At most r, any r≥5 | 10 | 14 | 15 |

For exact radii 0–2 or 19–21, no reads are needed: complementing all 21 corrupted coordinates reduces the latter to the former. For exact radii 3–18, *the entire family* of admissible fixed banks is independent of the radius for any stipulated read distance, not just the optimum sizes in the table. In the at-most model the entire family stabilizes at five. In particular at most five flips plus one read erasure takes four more fixed reads than exactly five plus one read erasure.

## The odd-support seam

Two distinct originals at distance d share an exact-r corruption iff d is even and d/2≤r≤21−d/2. With only an upper bound r they share a corruption iff d≤2r, with either parity allowed. For a fixed bank their difference must hit ≥1, 2, or 3 read coordinates for the three columns. If one required support contains another, it is redundant at every hit multiplicity.

The six-arc supports (490 in total) generate **all** even nonzero supports under containment. Once the error count is not specified, two further minimal support shapes appear, which the replay identifies as *all* labellings of:

- Seven arcs: K₂,₃ with an added edge joining its two degree-three vertices (210 supports).
- Nine arcs: three triangles sharing one vertex and otherwise disjoint (105 supports).

Together these 805 support graphs generate every pair difference under containment. This is a marked support result on the 21 physical arcs, distinct from the [distance geometry of the 35 unsigned face coordinates](https://github.com/eliottcassidy2000/math/blob/430c966540b81be0f4ff111f82aff4b2fb394e62/research/euclid-paley7-face-code-point-plane-geometry.md). In particular parity of the corruption promise is essential: the odd support graphs are not present in the exact-radius bank requirement. There are 945,42,105 optimal banks in the first nontrivial row, 525,105,217 at most four, and 210,10,605,217 from at most five.

## Replay
```js

const E=[],P=[1,2,4],idx=Array.from({length:7},()=>new Int8Array(7));
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){idx[i][j]=idx[j][i]=E.length;E.push([i,j]);}
const C=new Set;
function perm(L=[]){if(L.length<7){for(let j=0;j<7;j++)if(!L.includes(j))perm([...L,j]);return}
 let w=0;for(let j=0;j<E.length;j++){const [a,b]=E[j];if(P.includes((L[b]-L[a]+7)%7))w|=1<<j;}C.add(w);
}perm();
const assert=b=>{if(!b)throw Error("audit")};assert(C.size===240);
const N=1<<21,pc=new Uint8Array(N);for(let x=1;x<N;x++)pc[x]=pc[x&(x-1)]+1;
const D=Array.from({length:22},()=>new Set),L=[...C];
for(let i=0;i<L.length;i++)for(let j=0;j<i;j++){const v=L[i]^L[j];D[pc[v]].add(v)}
const minSupports=exact=>{let B=[];for(let d=1;d<=21;d++)if(!exact||d%2===0)for(let x of D[d])if(!B.some(v=>(x&v)===v))B.push(x);return B;};
const a=minSupports(true),b=minSupports(false);
assert(String([a.length,...[6,7,9].map(d=>b.filter(x=>pc[x]===d).length)])==="490,490,210,105"&&b.length===805);
const arc=(i,j)=>1<<idx[i][j],theta=new Set,wind=new Set;
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){
 let O=[0,1,2,3,4,5,6].filter(x=>x!==i&&x!==j);
 for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)for(let c=b+1;c<5;c++)theta.add([O[a],O[b],O[c]].reduce((s,k)=>s|arc(i,k)|arc(j,k),arc(i,j)));
}
for(let i=0;i<7;i++){let O=[0,1,2,3,4,5,6].filter(x=>x!==i);
 function pair(V,s){if(!V.length){wind.add(s);return}for(let j=1;j<V.length;j++)pair(V.slice(1).filter((_,k)=>k!==j-1),s|arc(V[0],V[j]));}
 pair(O,O.reduce((s,j)=>s|arc(i,j),0));
}
assert(b.every(x=>pc[x]===6||pc[x]===7&&theta.has(x)||pc[x]===9&&wind.has(x))&&theta.size===210&&wind.size===105);
function fixed(S,t){
 const bad=new Uint8Array(N);
 for(let x of S){if(t===1)bad[x]=1;
  else for(let u=x;u;u&=u-1){let a=u&-u;if(t===2)bad[x^a]=1;else for(let v=u^a;v;v&=v-1)bad[x^a^(v&-v)]=1;}
 }
 for(let h=1;h<N;h*=2)for(let j=0;j<N;j+=2*h)for(let i=j;i<j+h;i++)bad[i+h]|=bad[i];
 let size=22,num=0;
 for(let x=0;x<N;x++)if(!bad[x]){const z=21-pc[x];if(z<size){size=z;num=0}if(z===size)num++;}
 return [size,num];
}
const tests=[a,b.filter(x=>pc[x]<=7),b].map(S=>[1,2,3].map(t=>fixed(S,t)));
assert(JSON.stringify(tests)==="[[[9,945],[10,42],[14,105]],[[10,525],[12,105],[15,217]],[[10,210],[14,10605],[15,217]]]");

```
