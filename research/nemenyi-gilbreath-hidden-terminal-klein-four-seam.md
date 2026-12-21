# Hiding the terminal mark creates a rank-four seam at half-span 21

In the cap-five wheel-1155 fourth-row model, fix the incoming four-gap history, the physical cut and its gap index, the total half-span, and the fourth-row word. **Drop only the terminal four-entry register**, not the terminal physical position. The least half-span at which a pinned seam can have rank at least three is then **21**. At that span there are eight qualifying observation/cut combinations: four of rank three and four of rank four. All are at root residue 997, at half-offset 11 after exactly three gaps. This contrasts with the [span-22 checkerboard with a fixed terminal register](https://github.com/eliottcassidy2000/abstract-structures/blob/948870c4bee2be3ae58046c0a98786f67cbb78dc/concepts/marked-path-jet-comparison/gilbreath-span22-checkerboard-prime-lifts.md). The [all-span total-unimodularity result](https://github.com/eliottcassidy2000/math/blob/aa4d361697b60432b7b1153ae637c1269e26fcf3/research/erdos-gilbreath-wheel105-all-span-total-unimodularity.md) concerns the integral lattice, not the size of this rank.

## Exact group law on the marked cut

Use history 3343, giving incoming edge (3,1,0,1). Index the prefixes (335,353,515,533) and suffixes (1333,1351,1513,1531) by 0,1,2,3 in those orders. The prefixes all spend 11, the suffixes all spend 10. The observed word is
```
L[i XOR j],  L = (0012002, 0012020, 0012222, 0012200).
```
For any named L, its four accepted pairs form a permutation matrix of rank four over every field. No cut position was lost: this is the character table's underlying Klein-four addition law, not a direct sum across hidden positions. Applying the terminal read splits any one of these permutation matrices into four singleton choices: the suffixes end in the four different states (3,0,0,2), (1,4,2,2), (3,2,2,2), (1,2,0,2). The cap-five wheel does not let a common continuation hide the distinction by simply running out the memory. From physical residue 1039 the only next two gaps are 5 then 1; the first emits 0 for all four terminal states, the second emits 2,2,0,0. Hence the four branches separate before the old register can be overwritten along that common extension.

The other four minimum records start in edge (4,1,1,1), whose three prefixes are 335,353,533. The exact finite search found no pinned rank-three minor **with** the terminal state fixed through half-span 60. It visited 1,028,809 groups with at least three paths, and 24,934 pinned blocks with at least three rows and three columns. Thus the rank-four example with an unread terminal state is not a marked rank-three witness.

## Arithmetic input and scope

With history 3343 the common union of all sixteen marked tapes is
```
-26,-20,-14,-6,0,6,10,12,16,22,24,30,34,36,40,42.
```
It misses a residue at every prime: check the primes through 13 directly, and any prime above the union size cannot be covered. Hence one root phase works for divisibility tests on every finite wheel. For a selected tape, choosing fresh distinct primes larger than 68 forces each skipped odd position separately without hitting a retained position. The selected tuple is then realizable conditional on simultaneous primality, not unconditionally. The same guards cannot impose all sixteen different adjacencies at a single root.

## Replays

The cap-five automaton stores the exact right edge of the preceding four gaps. The first replay keys by physical half-span and output word. At each cut, group by prefix half-span and form the literal incidence matrix. The determinant tests exclude all rank-three minors below 21 and enumerate the eight minimum records.

```js
function autom(W,r){const ok=x=>x%3&&x%5&&x%7&&x%11,V=Array.from({length:W},(_,i)=>i).filter(ok);let S=[],seen=new Set();function go(p,E,k){if(k===r){let x=[p,...E];if(!seen.has(x.join())){seen.add(x.join());S.push(x)}return}for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));go(q,e,k+1)}}for(let p of V)go(p,[],0);let id=new Map(S.map((x,i)=>[x.join(),i])),T=S.map(([p,...E])=>{let a=Array.from({length:5},()=>[]);for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));a[e.pop()].push(id.get([q,...e].join()))}return a});return {S,T}}
const {S,T}=autom(1155,4),id=new Map(S.map((x,i)=>[x.join(),i])),W=1155;
const K=21;let best=K+1,found=null,checks=0,all=[];
function inspect(G,i,u,w){if(G.length<3||u>best)return;
for(let t=1;t<G[0].length;t++){const B=new Map();for(let g of G){const l=g.slice(0,t),p=[...l].reduce((a,b)=>a+ +b,0);if(!B.has(p))B.set(p,[]);B.get(p).push(g);}
for(let [p,words] of B){if(words.length<3)continue;const A=[...new Set(words.map(x=>x.slice(0,t)))],C=[...new Set(words.map(x=>x.slice(t)))];if(A.length<3||C.length<3)continue;checks++;
 const W=new Set(words),J=A.map(x=>C.map(y=>+W.has(x+y)));
 for(let a=0;a<J.length-2;a++)for(let b=a+1;b<J.length-1;b++)for(let c=b+1;c<J.length;c++)for(let d=0;d<C.length-2;d++)for(let e=d+1;e<C.length-1;e++)for(let f=e+1;f<C.length;f++){const x=J[a],y=J[b],z=J[c];let v=x[d]*(y[e]*z[f]-y[f]*z[e])-x[e]*(y[d]*z[f]-y[f]*z[d])+x[f]*(y[d]*z[e]-y[e]*z[d]);if(v){best=u;found={u,w,p,t,start:S[i],A,C,J,v,words};all.push(found);return}}
}}
}
for(let i=0;i<S.length;i++){let M=new Map();function dfs(j,u,w,g){if(u>Math.min(K,best))return;if(g){let key=u+':'+w,z=M.get(key);if(z)z.push(g);else M.set(key,[g]);}for(let e=0;e<5;e++)for(let k of T[j][e])dfs(k,u+S[k][1],w+e,g+S[k][1]);}dfs(i,0,'','');for(let [k,G]of M){const [u,w]=k.split(':');inspect(G,i,+u,w)}}
if(best!==21||all.length!==8||all.some(x=>x.u!==21||x.p!==11||x.t!==3||x.start[0]!==997))throw Error('census');
const P=["335","353","515","533"],R=["1333","1351","1513","1531"],labels=["0012002","0012020","0012222","0012200"];
function step(E,g){let x=+g,v=[x];for(let y of E)v.push(x=Math.abs(x-y));return v}
function read(E,w){let o='';for(let g of w){let v=step(E,g);o+=v.pop();E=v}return [E,o]}
const E=Array.from("3343").reduce(step,[]);
for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(read(E,P[i]+R[j])[1]!==labels[i^j])throw Error('Latin square');
const offsets=(w,start=0)=>[start,...Array.from(w,g=>start+=2*+g)];
let u=new Set(offsets("3343",-26));for(let p of P)for(let r of R)for(let x of offsets(p+r))u.add(x);
for(let p of [2,3,5,7,11,13,17,19])if(new Set([...u].map(x=>(x%p+p)%p)).size===p)throw Error('admissibility');
if(u.size!==16)throw Error('union');
console.log({best,checks,counts:all.map(x=>x.A.length),u:[...u].sort((a,b)=>a-b)});
```

For the fixed-terminal census use the same automaton at the start of this block, then the following code. At half-span ≤60, a fixed start and end residue determine the span uniquely, so the endpoint group needs no separate span key.

```js
const K=60;let first=null,groups=0,n=0;
for(let i=0;i<S.length;i++){
 let M=new Map();function rec(j,u,w,g){if(g){let k=j+":"+w,x=M.get(k);if(x)x.push(g);else M.set(k,[g]);}for(let e=0;e<5;e++)for(let v of T[j][e]){let a=S[v][1];if(u+a<=K)rec(v,u+a,w+e,g+a);}}
 rec(i,0,'','');
 for(let [key,G] of M)if(G.length>=3){groups++;const u=[...G[0]].reduce((a,b)=>a+ +b,0);if(first&&u>first.u)continue;
  for(let t=1;t<G[0].length;t++){const B=new Map();for(let g of G){const l=g.slice(0,t),p=[...l].reduce((a,b)=>a+ +b,0);if(!B.has(p))B.set(p,[]);B.get(p).push(g);}
   for(let [p,words] of B)if(words.length>=3){const A=[...new Set(words.map(x=>x.slice(0,t)))],C=[...new Set(words.map(x=>x.slice(t)))];if(A.length<3||C.length<3)continue;n++;const W=new Set(words),J=A.map(x=>C.map(y=>+W.has(x+y)));for(let a=0;a<J.length-2;a++)for(let b=a+1;b<J.length-1;b++)for(let c=b+1;c<J.length;c++)for(let d=0;d<C.length-2;d++)for(let e=d+1;e<C.length-1;e++)for(let f=e+1;f<C.length;f++){const x=J[a],y=J[b],z=J[c];const D=x[d]*(y[e]*z[f]-y[f]*z[e])-x[e]*(y[d]*z[f]-y[f]*z[d])+x[f]*(y[d]*z[e]-y[e]*z[d]);if(D&&(!first||u<first.u))first={u,i,S:S[i],key,t,p,A,C,J,D,G};}
  }}
 }
}
if(groups!==1028809||n!==24934||first!==null)throw Error('marked rank-three census');
console.log({groups,n,first});
```
