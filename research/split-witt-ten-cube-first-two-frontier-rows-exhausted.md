# The first two ten-cube frontier steps have no nonnested boards

The [ten-cube frontier](https://github.com/eliottcassidy2000/math/blob/654bd8507f205a930ec3ec32ac93cf9a40c80cfb/research/weil-split-witt-ten-cube-complete-mixed-frontier.md) is attained by deleting contact endpoints from the unique [80-center, 64-mark board](https://github.com/eliottcassidy2000/math/blob/2193413710014f91d2538ab2ea3ea871a89ebfc8/research/weil-split-witt-ten-cube-optimal-contact-orbit.md). The recent [deletion-orbit census](https://github.com/eliottcassidy2000/math/blob/b57e4ca8df6f9c2b08137b6333f9b7212c4866ce/research/split-witt-ten-cube-deletion-orbits-unique-parent.md) describes that nested family. Here we show the 79-center and 78-center optima are **exhausted** by it.

| Centers | Actual marked centers | Isometry classes | Labelled boards |
|--:|--:|--:|--:|
|79|65|1|928,972,800|
|78|66|8|6,502,809,600|

At 78 there are three balanced 39+39 classes and five 40+38 classes. Every board on these two rows has exactly one saturated parent.

## Why the 38-shore deficiency is the only new obstruction

Each parity shore has distance at least four and punctures bijectively to a distance-three code on nine coordinates. Restoration of a same-parity shore is equivalent to extending the punctured code. The [three 39-word classes](https://users.aalto.fi/~pat/opt/39.txt) have one extension each, to the unique 40-word code. This proves completability for 79 (40+39) and for the balanced 78 case. Using the [58 published 38-word classes](https://users.aalto.fi/~pat/opt/38.txt), exactly 45 have two possible new words, which are compatible and yield a *unique* completion; the other thirteen have no possible new word. These catalogue inputs come from [Östergård, Baicheva and Kolev](https://users.aalto.fi/~pat/72.html).

Now fix each of the thirteen noncompletable 38-shores in turn and scan every possible opposite 40-shore. As in Weil's proof, quotient the 10! coordinate permutations by the 320 projections of the Best-code stabilizer and apply all 512 odd translations, giving 5,806,080 opposite shores each. All **75,479,040** tested pairs have more than six contacts, whereas an optimal 78/66 board has exactly six. Thus no noncompletable 38-shore participates. The check needs only a nearest-neighbor indicator of the fixed 38-shore and can stop as soon as the seventh contact appears.

Restoration adds at most one contact per new word since contacts form a matching and the two restored shores have distance four internally. Because a full 80-set has at least eight contacts, restoration adds exactly one per new word. No two restored words contact each other: each of them must have a different contact to an old word. Removing them is therefore exactly a choice of one endpoint from each of one or two distinct contact edges.

## Counting, and the next restricted rows

The unique parent has 58,060,800 labelled copies. Each has 16 one-end deletions and 4·binom(8,2)=112 two-end deletions, with no overlap between parents by unique completion. Its order-64 stabilizer acts transitively on the 16 endpoints. On two-end deletions the orbit sizes are 8, 8, 8, 8, 16, 16, 16, 32. The balanced classes have orbit sizes 8, 16, 32. We independently recover these from the permutation action below. For the other descendant rows, the earlier nested-family census remains distinct from a global classification.

A further consequence is that every optimal 77/67 with shore split 39+38 is nested: extend the 39 by its one word, which stays on the 78/66 frontier. At 76/68, a balanced 38+38 board can be nonnested only if **both** shores are noncompletable; if one completes, add its two words and invoke the 78/66 result. We do not settle the other shore splits.

## Archive lenses

- [March good-deletion bottleneck](https://github.com/eliottcassidy2000/math/commit/44a571b93c82274800e8953ac149daaa748f0333): deletion can move between different extremal strata; do not infer the reverse operation is possible.
- [August constant Cohn orbit](https://github.com/eliottcassidy2000/math/commit/25d128e5dd44aaf9fad0ceaad8767365c7686a60): reduce by the exact stabilizer before claiming exhaustiveness.
- [November tournament Hamilton inverse and completion gap](https://github.com/eliottcassidy2000/math/commit/fa2b75970b49c6d8d8a14498de006e6121cf2810): a completion closure needs a witness and an obstruction register, not a count alone.

## Replay

Run as an ES module in Node with network access to the public catalogue. The scan stops at the seventh contact; it does not compute the exact minimum among the thirteen rejected classes. The final output includes the labelled deletion-orbit histogram.

```js

const C=[0,63,85,90,99,142,147,184,201,228,267,278,293,332,377,413,418,455,464,510,519,537,554,621,624,673,694,706,732,763,819,828,833,863,870,900,922,943,1000,1013];
const pc=x=>{let t=0;for(;x;x&=x-1)t++;return t;};
const valid=new Uint8Array(1024);for(const x of C)valid[x]=1;
const code=(x,p)=>{let y=0;for(let i=0;i<10;i++)if(x>>i&1)y|=1<<p[i];return y;};
function pairs(t){const T=C.map(x=>x^t).filter(x=>pc(x)===4);return Array.from({length:10},(_,i)=>Array.from({length:10},(_,j)=>T.reduce((s,x)=>s+(x>>i&x>>j&1),0)));}
const M=pairs(0), sig=M.map(r=>r.slice().sort((a,b)=>a-b).join(","));
const group=[];
for(const t of C){
 const N=pairs(t),ns=N.map(r=>r.slice().sort((a,b)=>a-b).join(",")),p=[];
 function visit(k,mask){if(k===10){if(C.every(x=>valid[code(x,p)^t]))group.push([p.slice(),t]);return;}
 for(let j=0;j<10;j++)if(!(mask>>j&1)&&sig[k]===ns[j]&&p.every((x,i)=>M[k][i]===N[j][x])){
 p.push(j);visit(k+1,mask|(1<<j));p.pop();
 }}
 visit(0,0);
}
const kernel=C.filter(t=>C.every(x=>valid[x^t]));if(group.length!==320||kernel.length!==1)throw Error("Aut");
const use=Array.from({length:10},(_,i)=>[...new Set(group.filter(([p])=>p.slice(0,i).every((x,k)=>x===k)).map(([p])=>p[i]))]);

const PP=[],Ts=Array.from({length:1024},(_,i)=>i).filter(i=>pc(i)%2);
function walk(p,used,threshold){if(p.length===10){PP.push(Uint16Array.from(C,x=>code(x,p)));return}
const i=p.length;for(let j=threshold[i]+1;j<10;j++)if(!(used>>j&1)){const h=threshold.slice();for(const k of use[i])if(k>i)h[k]=Math.max(h[k],j);
walk([...p,j],used|(1<<j),h);}}
walk([],0,Array(10).fill(-1));
const p39=await published(39,3), p38=await published(38,58);
if(p39.map(A=>extra(A).join(",")).join(";")!=="139;141;201")throw Error("39 completion");
const NC=[], distribution={};
for(const A of p38){const z=extra(A);
 const opts=z.reduce((m,x,i)=>m+z.slice(i+1).filter(y=>pc(x^y)>=3).length,0);
 const k=z.length+":"+opts;distribution[k]=(distribution[k]||0)+1;
 if(!opts)NC.push(A);
}
if(distribution["0:0"]!==13||distribution["2:1"]!==45)throw Error("38 completion");
async function published(M,k){
 const f=await fetch("https://users.aalto.fi/~pat/opt/"+M+".txt");
 if(!f.ok)throw Error(f.status);
 const a=(await f.text()).trim().split(/\s+/).map(Number),A=[];
 if(a[0]!==k||a[1]!==9||a.length!==2+k*(M+1))throw Error("archive header");
 for(let i=2;i<a.length;i+=M+1){if(a[i]!==M)throw Error("code size");const B=a.slice(i+1,i+M+1);
 if(B.some((x,k)=>B.slice(k+1).some(y=>pc(x^y)<3)))throw Error("distance");A.push(B);}
 return A;
}
function extra(A){return Array.from({length:512},(_,i)=>i).filter(x=>A.every(y=>pc(x^y)>=3));}
const stat=[];
for(let j=0;j<NC.length;j++){
 const wheel=new Uint8Array(1024),B=NC[j].map(x=>x+(pc(x)%2)*512);
 for(const x of B)for(let i=0;i<10;i++)wheel[x^(1<<i)]=1;
 let hits=0,min=40,witness=null;
 for(let p=0;p<PP.length;p++){const A=PP[p];for(const s of Ts){
  let c=0;for(let i=0;i<40&&c<=6;i++)c+=wheel[A[i]^s];
  if(c<=6){hits++;min=Math.min(min,c);if(!witness)witness=Array.from(A,x=>x^s);}
 }}
 if(hits)throw Error("unexpected near-frontier shore "+j);stat.push(hits);
}
if(PP.length!==11340||group.length!==320)throw Error("cosets");console.log(distribution,stat);
const B0=[41,518,800,781,302,133,684,651,392,419,28,565,50,273,794,656,191,436,953,919,100,584,79,322,875,234,743,493,961,974,638,595,376,852,375,241,733,214,475,1010];
const t0=B0[0],p0=Array.from({length:10},(_,i)=>{
for(let j=0;j<10;j++)if(C.every((x,k)=>(x>>i&1)===((B0[k]^t0)>>j&1)))return j;
throw Error("representative map");
});
if(new Set(p0).size!==10)throw Error("map");
const key=a=>a.slice().sort((x,y)=>x-y).join(",");
const S=C.concat(B0),K=key(S),g0=group.filter(([p,t])=>key(S.map(x=>code(x,p)^t))===K);
const F=g0.concat(group.map(([p,t])=>[p.map(j=>p0[j]),code(t,p0)^t0]).filter(([p,t])=>key(S.map(x=>code(x,p)^t))===K));
const E=[];for(const a of C)for(const b of B0)if(pc(a^b)===1)E.push([a,b]);
const P=E.flat();
const U=F.map(([p,t])=>P.map(x=>P.indexOf(code(x,p)^t)));
function shape(D){const bits=D.reduce((m,i)=>m|(1<<i),0);return Math.min(...U.map(p=>D.reduce((m,i)=>m|(1<<p[i]),0)))}
const histo=Array.from({length:9},()=>new Map());
const split=Array.from({length:9},()=>new Map());
function rec(i,D,a,b){
 if(i===E.length){
  const r=shape(D),j=a+b, z=histo[j];z.set(r,(z.get(r)||0)+1);
  if(Math.abs(a-b)<=1){const w=split[j];w.set(r,(w.get(r)||0)+1);}return;
 }
 rec(i+1,D,a,b);rec(i+1,[...D,2*i],a+1,b);rec(i+1,[...D,2*i+1],a,b+1);
}
rec(0,[],0,0);
console.log(F.length,histo[1].size,histo[2].size,split[2].size,[...histo[2].values()].sort((a,b)=>a-b));
```
