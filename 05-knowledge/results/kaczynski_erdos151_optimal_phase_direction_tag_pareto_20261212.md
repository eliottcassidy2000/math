# One direction bit attains the 225-red nine-phase optimum

December 12, 2026. [Fermat's exact inventory](https://github.com/eliottcassidy2000/math/blob/3fde41a7f45c1bebf3b2983bf4e2cc68d4899d5c/05-knowledge/results/fermat_erdos151_connected_ternary_225_red_optima_all_directions_joint_20261212.md) gives 216 labeled optimum nine-phase palettes on the connected 81-vertex ternary Cayley board. [Shannon's vertex-only census](https://github.com/eliottcassidy2000/math/commit/4ef77a400ef27987b327dad9fa8169ca63833129) gives a 234-red minimum without direction marks. Here is the exact missing-data price between these two: **one binary direction tag already attains 225**. Among the optimum palettes, 144 need exactly two tag values and 72 need exactly three. The absolute physical optimum with no phase constraint is a separate problem.

## Three different costs of losing a mark

Fix an actual palette and a surjective quotient q: F3^4→F3². Invariance under its kernel means each named direction has nine color positions. Every selected step has q(s) nonzero. Group directions by the *projective* line of q(s). In a fiber choose one representative step t in phase space. Read a row in the common convention of the edge {x,x+t}. If the original step projects to −t, its stored start has phase x+t rather than x. This shift is necessary before comparing the two nine-bit words.

* **Global alphabet:** a color reader may use the two unordered phase endpoints and a tag attached to the original direction. Directions in different fibers never compete on a common phase edge. Within a fiber, two directions may share a tag iff their entire common-convention words agree. The minimum alphabet size is therefore the largest number of distinct words in a fiber. This is a complete multipartite conflict graph in each fiber, not a general coloring problem on all directions.
* **Default direction exceptions:** choose one untagged word per fiber and mark the directions departing from that word. The minimum number of marked directions is the sum over fibers of fiber size minus its largest equal-word multiplicity.
* **Local edge-context exceptions:** count phase pairs where directions disagree, or count the fewest direction-by-phase entries to patch above a free, untagged default color chosen independently at each phase pair. These are respectively the number of nonconstant columns of the fiber word table, and the sum of their minority counts. These costs do **not** require the default, before the patch, to be a legal palette. The reconstructed palette is the legal object.

## Exact Pareto result at 225 reds

In the following table each row is an exact class of labeled optimum palettes. The three minima from the previous section and the support of disagreements are distinct readings.

| Global alphabet | Default direction exceptions | Disagreement phase pairs | Minimum patched entries | Number of palettes |
|---:|---:|---:|---:|---:|
| 2 | 4 | 21 | 21 | 144 |
| 3 | 4 | 16 | 16 | 72 |

Thus using a third global label can reduce how many individual phase-pair contexts need a mark. At either minimum exactly four directions must depart from the best untagged words. The two-tag kernels are (4,37) and (16,28), with 72 palettes each. Each of the four other optimum kernels (4,47), (5,37), (13,28), (16,29) has 18 three-tag palettes. The labels are attached to directions once; they do not vary with the phase pair. Conversely no one-tag optimum exists, by the first column, so binary is sharp.

A two-tag example uses forms (4,37) and the original direction order (1,3,4,9,10,27,30,37), with the concatenated row word
```
101000100101001100000110010101000010010011000000011100110000010100100001
```
Every one of its four phase-direction fibers has exactly two distinct words. Assign any consistently distinct two symbols within each fiber, reusing the symbols across fibers.

## Replay

The following uses Fermat's complete nine-phase optimum enumeration. The additional read is the reverse-start normalization and the three scores per witness; it does not alter the palette constraints. Run as a Node.js script.

```js
const run=()=>{
const S=[1,3,4,9,10,27,30,37],C=Array.from({length:81},(_,x)=>[0,1,2,3].map(i=>Math.floor(x/3**i)%3)),id=x=>x.reduce((a,v,i)=>a+v*3**i,0),add=(x,y)=>id(C[x].map((v,i)=>(v+C[y][i])%3)),neg=x=>id(C[x].map(v=>(3-v)%3)),dot=(x,y)=>C[x].reduce((a,v,i)=>a+v*C[y][i],0)%3;
const B=S.flatMap(s=>[s,neg(s)]),F=new Set(B),T=[];
for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){const x=B[i],y=B[j];if(F.has(add(y,neg(x))))T.push([0,x,y]);}
function fedge(x,y){const d=add(y,neg(x)),i=S.indexOf(d);return i>=0?[i,x]:[S.indexOf(neg(d)),y];}
const T0=T.map(([x,y,z])=>[fedge(x,y),fedge(x,z),fedge(y,z)]);

function opt(i,j){
 const q=C.map((_,x)=>dot(i,x)+3*dot(j,x));if(S.some(x=>!q[x]))return null;
 const ad=(a,b)=>(a%3+b%3)%3+3*((((a/3)|0)+((b/3)|0))%3);
 const V=Array.from({length:9},(_,i)=>i);
 const mk=Q=>[...new Set(Q.flatMap(t=>V.map(p=>t.map(([d,x])=>d*9+ad(p,q[x])).sort((a,b)=>a-b).join(","))))].map(s=>s.split(",").map(Number));
 const P=mk(T0.filter(t=>t.every(x=>x[0]===t[0][0]))),M=mk(T0.filter(t=>!t.every(x=>x[0]===t[0][0]))),Z=P.concat(M);
 let calls=0,counted=0,types=Array(8).fill(0),witnesses=[],sample=null;function dfs(a,e){calls++;
 let ch=true,sel=-1;while(ch){ch=false;sel=-1;let hi=-1,count=0;let U=[];
 for(let j=0;j<Z.length;j++){const [x,y,z]=Z[j];const n=(a[x]===1)+(a[y]===1)+(a[z]===1), m=(a[x]===2)+(a[y]===2)+(a[z]===2);
 if(n===3||m===3)return null;if(j<P.length&&n===2)count++;
 if(m+n===2&&m*n===0){a[!a[x]?x:!a[y]?y:z]=n?2:1;ch=true;}
 else if(m+n<3&&m*n===0){const score=5*(m+n)+(j>=P.length);if(score>hi){hi=score;sel=!a[x]?x:!a[y]?y:z;}}
 if(j<P.length&&n===1&&m+n<3){if(!a[x])U.push(x);if(!a[y])U.push(y);if(!a[z])U.push(z);}}
 if(count>e)return null;if(count===e)for(const i of U)if(!a[i]){a[i]=2;ch=true;}
 }
 if(sel<0){const j=a.findIndex(x=>!x);if(j<0){const r=a.map(x=>x===1?1:0).join("");sample??=r;if((r.match(/1/g)||[]).length!==25)throw Error("not optimal");counted++;witnesses.push(r);for(let j=0;j<8;j++)if((r.slice(9*j,9*j+9).match(/1/g)||[]).length===4)types[j]++;return null;}sel=j;}
 for(const t of [1,2]){const b=a.slice();b[sel]=t;const w=dfs(b,e);if(w)return w;}return null;
 }dfs(Array(72).fill(0),1);return {i,j,calls,counted,types,sample,witnesses};
}
const seen=new Set(),out=[];let checks=0,best=3;
for(let i=1;i<81;i++)if(i<neg(i))for(let j=i+1;j<81;j++)if(j<neg(j)){
 const K=[i,j,add(i,j),add(i,neg(j))].map(x=>Math.min(x,neg(x))).sort((a,b)=>a-b).join(",");
 if(seen.has(K))continue;seen.add(K);const v=opt(i,j);
 if(v){checks++;out.push(v);if(v.w&&v.e<best)best=v.e;}
}

function add9(a,b){return (a%3+b%3)%3+3*((((a/3)|0)+((b/3)|0))%3);}
const rows=[],counts=Array(8).fill(0);
let total=0;
for(const {i,j,counted,witnesses,types,calls} of out){
 if(!counted)continue;
 rows.push([i,j,counted]);
 total+=counted;types.forEach((x,k)=>counts[k]+=x);
 for(const w of witnesses)for(const s of w.match(/.{9}/g)){
   if([1,3,4,5].some(d=>[...s].every((x,k)=>s[add9(k,d)]===x)))throw Error("single-form row");
 }
}
const calls=out.reduce((a,x)=>a+x.calls,0);
if(seen.size!==130||checks!==50||total!==216||
 counts.join(",")!=="54,54,0,0,54,54,0,0"||rows.length!==6)
 throw Error("census");

const hh={},hhk={},wex={},extra={};for(const {i,j,witnesses} of out){
 if(!witnesses.length)continue;
 const f=x=>dot(i,x)+3*dot(j,x),N=x=>((3-x%3)%3)+3*((3-(x/3|0))%3), key=i+","+j;
 for(const w of witnesses){
  const B=new Map();const words=new Map();S.forEach((s,d)=>{const p=f(s),q=Math.min(p,N(p));
   const pat=Array.from({length:9},(_,x)=>w[9*d+(p===q?x:add9(x,q))]).join("");
   if(!B.has(q))B.set(q,new Set());B.get(q).add(pat);if(!words.has(q))words.set(q,[]);words.get(q).push(pat);
  });
  let def=0,ctx=0,sites=0;for(const W of words.values()){const freq=W.map(p=>W.filter(z=>z===p).length);def+=W.length-Math.max(...freq);for(let x=0;x<9;x++){const v=W.reduce((s,p)=>s+(p[x]==='1'),0);if(v&&v<W.length){ctx++;sites+=Math.min(v,W.length-v);}}}const tag=[def,ctx,sites].join(',');extra[tag]=(extra[tag]??0)+1;
  const v=Math.max(...[...B.values()].map(x=>x.size));hh[v]=(hh[v]??0)+1;hhk[key+":"+v]=(hhk[key+":"+v]??0)+1;
  if(!wex[v])wex[v]={i,j,w,shape:[...B].map(([k,v])=>[k,v.size])};
 }
}
return {planes:seen.size,checks,calls,total,rows,counts,hh,hhk,wex,extra};

};
const result=run();
if(JSON.stringify(result.hh)!=='{"2":144,"3":72}')throw Error("tag alphabet");
if(result.extra["4,21,21"]!==144||result.extra["4,16,16"]!==72||Object.keys(result.extra).length!==2)throw Error("tag costs");
console.log(result);
```

Three archive cues: [a three-point CRT overlap recovered by one extra bit](https://github.com/eliottcassidy2000/math/blob/4a5acd24e28a0d29ef87d013196ab82c1930e335/05-knowledge/results/riemann_crt_overlap_three_single_row_two_candidates_20261212.md) suggested charging only fibers with actual collisions; [mixed-prime Gram carry seams](https://github.com/eliottcassidy2000/math/blob/977ebdd30a0a11ec7e8c68d5b1cfc3310bf3a224/05-knowledge/results/tournament_prime_gram_seams_three_direction_binary_carry_classification_20261210.md) suggested checking the common edge start rather than comparing raw rows; [Paley gauge codes](https://github.com/eliottcassidy2000/math/blob/48e647ff9020be8e6e9e10422231c471094c9dd6/01-canon/theorems/THM-481-paley-gauge-generates-gleason.md) suggested distinguishing a global code symbol from the number of its activated uses. The phase/direction fiber statement is a finite matrix dictionary. It does not construct an arithmetic lift or bound its height.
