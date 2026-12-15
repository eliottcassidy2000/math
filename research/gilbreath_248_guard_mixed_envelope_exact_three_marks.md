# Sharp three-mark certificate with both cold and hot envelopes relaxed

Keep the [fixed three-plateau 248-gap guard](https://github.com/eliottcassidy2000/math/blob/34a9f89a7b148e9eeeb86eb80533df2272721e1a/research/gilbreath_248_full_staggered_guard_exact_one_mark.md). The input is the actual depth-172 tape at offsets −80 through +180 relative to prime 191,913,031. This is a finite certificate under the following supplied residue envelopes, not a prime-gap bound.

Allow the following changes **simultaneously**:
1. The usual 0/4 switches are free, with a further option of 8 at the 22 previously certified offsets named in the linked proof.
2. Every one of the other hot heights above four can fall by four, as in the [single-step joint relaxation](https://github.com/eliottcassidy2000/math/blob/b34fea810cf81574407f7d024a25be722c4969f7/research/weil_gilbreath_248_guard_joint_hot_drop_exact_two_marks.md).
3. At +40,+41,+42 allow every nonnegative height in the same mod-four class up to its actual height, not just a single downward step. These are the three sites in the [separate hot-triple obstruction](https://github.com/eliottcassidy2000/each-problem/commit/a55b8c78cd66c556ae98ff963b89e32a254e2f64).
4. All other heights stay fixed.

**Exactly three named exact heights are necessary and sufficient.** Every minimum certificate consists of +98, one of +16 or +17, and one of +40,+41,+42, all at their actual values. Thus the two broader hot mechanisms do not create a fourth mark when combined with the whole cold enlargement. The two choices can instead be tested by the predicates: the sum at +16,+17 is at least 10, and at least one of +40,+41,+42 attains its original height.

For necessity, each row of the following table is a counterexample on its own, with all unlisted inputs fixed to the actual tape. Its support is disjoint from the other two.
 
| Edits | Failed guard cells: (ending offset, relative depth, raw height) |
|---|---|
| +98→0 | (98,1,6), (98,2,6) |
| +16→2 and +17→4 | (32,63,8), (34,63,8) |
| +40→4, +41→2, +42→0 | (66,31,8) |

For sufficiency branch simultaneously on the first source with a choice, retaining the exact available values for its alphabet. When the same switch occurs in both parents, use the same choice in both. If branch children coincide reuse the child. Induction over the folds verifies the finite decision diagram. Evaluate the six possible three-mark certificates by taking the maximum reachable terminal value at each guard cell. All pass. The necessity witnesses and certificates together prove uniqueness of the minimum family, not merely its size.

With the third check removed but the first two fixed, the only vulnerable guard cell in the test is the +66 descent at relative depth 31. The construction does not certify any of the input envelopes, all prime endpoints, or the other guard profiles.

## Replay
```js

const p0=191913031, lo=p0-7000,hi=p0+8500,bad=new Uint8Array(hi-lo+1);
for(let d=2;d*d<=hi;d++) for(let m=Math.ceil(lo/d)*d;m<=hi;m+=d)bad[m-lo]=1;
const P=Array.from(bad).flatMap((x,i)=>x?[]:[lo+i]), k=P.indexOf(p0);
const step=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i])), apex=a=>{while(a.length>1)a=step(a);return a[0];};
const out=Array.from({length:261},(_,j)=>apex(P.slice(k+j-80-172,k+j-80+1)));

const Y=out.slice(0,261), G=[], g=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
for(let j=-79;j<=180;j++)for(let d=g(j);d<=Math.max(g(j),g(j-1));d++)G.push([j,d]);
const c=[-80,4,5,20,21,22,23,28,30,31,37,44,46,48,50,51,52,53,54,58,60,61], h=[40,41,42];
function check(cold, hot, special={},full=[]){
const C=new Set(cold),H=new Set(hot);
const D=Y.map((v,i)=>{let j=i-80;if(j in special)return [special[j]];if(j===98)return [4];
if(H.has(j))return full.includes(j)?Array.from({length:Math.floor(v/4)+1},(_,k)=>v%4+4*k):[v-4,v];
if(v===0||v===4)return C.has(j)?[0,4,8]:[0,4];return [v];});
const V=Array(64).fill(999), E=Array(64), M=Array.from({length:64},(_,i)=>i),N=new Map(),Q=new Map();
function mk(v,A){if(A.every(x=>x===A[0]))return A[0];const k=v+":"+A.join();let i=N.get(k);if(i!==undefined)return i;
 i=V.length;if(i>=2000000)throw Error("node limit");V.push(v);E.push(A);M.push(Math.max(...A.map(x=>M[x])));N.set(k,i);return i;}
function abs(a,b){if(a===b)return 0;if(a<64&&b<64)return Math.abs(a-b);if(a>b)[a,b]=[b,a];
 const k=a*2000000+b;let i=Q.get(k);if(i!==undefined)return i;
 let v=Math.min(V[a],V[b]),A=V[a]===v?E[a]:null,B=V[b]===v?E[b]:null;
 i=mk(v,Array.from({length:D[v].length},(_,j)=>abs(A?A[j]:a,B?B[j]:b)));Q.set(k,i);return i;}
let R=D.map((a,i)=>mk(i,a));const hotCells=[];let witness=null;
function walk(i){let A={};while(i>=64){const u=V[i], a=E[i].findIndex(x=>M[x]>4);A[u-80]=D[u][a];i=E[i][a];}return A;}
for(let d=0;d<=63;d++){
 for(const [j,e] of G)if(e===d){let x=R[j+80-d];if(M[x]>4){hotCells.push([j,d,M[x]]);if(!witness)witness=walk(x);}}
 Q.clear();if(d<63)R=R.slice(1).map((v,i)=>abs(R[i],v));
}
return {bad:hotCells,nodes:N.size,witness};
}
const hot=Y.flatMap((v,i)=>v>4?[i-80]:[]);
const successes=h.flatMap(j=>[16,17].map(i=>[i,j,
  check(c,hot,{[i]:Y[i+80],[j]:Y[j+80]},h).bad]));
function concrete(edits){
 const A=[Y.map((v,i)=>edits[i-80]??v)];
 for(let t=1;t<=63;t++)A.push(step(A[t-1]));
 return G.filter(([j,d])=>A[d][j+80-d]>4).map(([j,d])=>[j,d,A[d][j+80-d]]);
}
const failures=[concrete({98:0}),concrete({16:2,17:4}),concrete({40:4,41:2,42:0})];
if(successes.some(x=>x[2].length)||JSON.stringify(failures)!==
   "[[[98,1,6],[98,2,6]],[[32,63,8],[34,63,8]],[[66,31,8]]]")
 throw Error(JSON.stringify({successes,failures}));
console.log({successes,failures});

```
