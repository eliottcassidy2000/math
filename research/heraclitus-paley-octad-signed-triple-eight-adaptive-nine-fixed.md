# Signed Paley octads: eight adaptive reads, nine fixed

Take the 240 oriented octad words of [Erdős's signed 56-coordinate lift](https://github.com/eliottcassidy2000/math/blob/5f6c667cf789fe61882ce64cf910b136c94e6880/research/erdos-paley7-octad-signed-triples-all-eight-charts.md). No corrupted board is supplied and global converse must be resolved. The available clean reads are individual original triple signs, with orientation of each triple set by increasing labels.

**Exactly eight adaptive reads and nine fixed reads suffice.** Remarkably the adaptive certificate uses only triples containing label 0, i.e. just one physical chart. A fixed nine-read bank is
```
134, 347, 045, 025, 067, 167, 267, 346, 245.
```
The fixed bank uses different anchors. These are orientation reads, not the 35 unsigned face queries, and there is no initial side information.

## Why no fixed eight can work

If eight coordinates uniquely identify 240 words, the readings omit only 16 vertices of the full eight-cube. Every product of two distinct coordinates sums to zero on the full cube, so its sum over the 240 reads would have absolute value at most 16. But the signed-triple tight frame proves correlation ±1/5 for any two triples sharing an edge, giving absolute sum 48. Hence an injective eight-bank would have to be an edge-disjoint triple packing.

Eight edge-disjoint triples use 24 of 28 pairs. Each label appears in at most three of the triples, since each occurrence uses two of its seven incident pairs. All eight labels must occur three times, so the leftover four pairs form a perfect matching. Relabel it to (01)(23)(45)(67). Cover the other 24 pairs exactly once using triples that avoid every matching edge. The finite recursion below finds exactly **eight** banks for that fixed matching, and each gives only **112** distinct read vectors. Relabelling may negate readings by a known coordinate sign but cannot change their number. This exhausts the fixed eight-bank possibility. Any smaller bank that worked could be padded to eight, also impossible. The nine displayed coordinates give 240 distinct vectors by direct checking.

## Adaptive certificate and replay

Seven binary answers cannot distinguish 240 candidates. At eight reads the tree below searches only triples containing 0, using the exact cardinality cutoff at each branch. The first two queries are 012 and 034 on every branch. Each nonleaf stores one query and its two children; an empty child is returned only at a singleton. The transcript is rechecked against all 240 words.

```js
const R=[1,2,4];const triples=[];for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++)triples.push([a,b,c]); const mod=x=>(x%7+7)%7;const det=(x,y)=>x===7?1:y===7?-1:x-y;
const eps=(x,y,z)=>R.includes(mod(det(x,y)*det(y,z)*det(z,x)));
const bits=a=>triples.map(([i,j,k])=>eps(a[i],a[j],a[k]));
let old=[0,1,2,3,4,5,6,7],base=bits(old);const M=new Map();
function go(a){if(a.length===7){a=[...a,7];let inv=0;for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)if(a[i]>a[j])inv^=1;
let w=bits(a),s=w.map(Number).join("");if(!M.has(s))M.set(s,[a,w,inv]);return;}for(let x=0;x<7;x++)if(!a.includes(x))go([...a,x]);}go([]);


const w=[...M.values()].map(a=>a[1].map(Number)), U=(1n<<240n)-1n;
const B=triples.map((_,i)=>w.reduce((m,a,j)=>m|(BigInt(a[i])<<BigInt(j)),0n));
const cs=m=>{let n=0;while(m){m&=m-1n;n++}return n;};
let calls=0;const memo=new Map;
function adapt(u,b,n=cs(u)){if(n<=1)return [];
 if(n>2**b||!b)return null;calls++;
 const key=u+'|'+b;if(memo.has(key))return memo.get(key);
 const opts=[];for(let i=0;i<56;i++){if(triples[i][0]!==0)continue;const x=u&B[i];if(!x||x===u)continue;const t=cs(x);if(t>2**(b-1)||n-t>2**(b-1))continue;opts.push([i,x,t]);}
 opts.sort((a,b)=>Math.abs(2*a[2]-n)-Math.abs(2*b[2]-n));let seen=new Set;
 for(let [i,x,t]of opts){
  let y=u^x;if(seen.has(x)||seen.has(y))continue;seen.add(x);
  let a=adapt(x,b-1,t);if(!a)continue;let c=adapt(y,b-1,n-t);if(!c)continue;
  let out=[i,a,c];memo.set(key,out);return out;
 }
 memo.set(key,null);return null;
}
const ad=[];let tree=null;for(let b=8;b<=11;b++){
 calls=0;memo.clear();const one=B[0];let x=adapt(one,b-1),y=x===null?null:adapt(U^one,b-1);ad.push([b,!!(x&&y),calls]);if(x&&y){tree=[0,x,y];break;}
}
const edges=[];for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)if((i^1)!==j)edges.push([i,j]);
const opt=[];triples.forEach((t,i)=>{if(new Set(t.map(x=>x>>1)).size<3)return;
let m=0;for(let j=0;j<24;j++)if(edges[j].every(x=>t.includes(x)))m|=1<<j;opt.push([m,i]);});
let packings=0, image={};function solve(m,sofar){if(!m){packings++;const hits=new Set(w.map(a=>sofar.reduce((h,i)=>2*h+a[i],0))).size;image[hits]=(image[hits]??0)+1;return;}
let b=m&-m;for(const [u,i]of opt)if((u&b)&&(u&m)===u)solve(m^u,[...sofar,i]);}
solve((1<<24)-1,[]);
const bank=["134","347","045","025","067","167","267","346","245"].map(s=>triples.findIndex(t=>t.join("")===s));
if(JSON.stringify(image)!=='{"112":8}'||packings!==8||!tree||!ad[0][1]||
 new Set(w.map(x=>bank.map(j=>x[j]).join())).size!==240)throw Error("census");
const leaves=new Set();
for(const x of w){let tr=tree,reply="",n=0;while(tr.length){const [i,one,zero]=tr;if(triples[i][0]!==0||++n>8)throw Error("chart or depth");reply+=x[i];tr=x[i]?one:zero;}leaves.add(reply);}
if(leaves.size!==240)throw Error("replay");
console.log(ad,packings,image,leaves.size);
```
