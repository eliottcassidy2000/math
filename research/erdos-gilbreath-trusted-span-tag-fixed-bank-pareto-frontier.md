# The trusted span alphabet versus a fixed second-bit bank

**FINITE-EXACT on the capped wheel.** At width seven, half-gaps are in 1–7 with at most two above 4. Take trusted parity and a trusted tag of the compressed span S=Σ floor(gap/2). Allow one wrong ternary comparison sign and independently one wrong fresh second bit. Unlike the [four-symbol, three-selected-read protocol](https://github.com/eliottcassidy2000/math/blob/2786a3e7a8b08dffb4f443e474dcb9359bf8bc19/research/gilbreath-width-seven-four-tag-wrong-sign-and-fresh-lie.md) and the [simpler modulo-four tag](https://github.com/eliottcassidy2000/math/blob/e716cf57b2915cb97a516696cbd643ddadf1c6cd/research/gilbreath-width-seven-optimal-span-alphabet-two-independent-errors.md), require **one bank of physical bit positions fixed before the parity, tag and sign report arrive**. No endpoint pins. The target is the first positive depth with left height >1, or never.

| Allowed tag symbols | Minimum universal fixed second bits |
| ---: | ---: |
| 1–3 | impossible even with full plane |
| 4 or 5 | **10** |
| 6 or more | **9** |

An optimal four-symbol tag on S=4,…,13 is `0,0,1,2,0,3,1,2,0,3`; read bit addresses `0,1,5,6,7,9,14,17,21,23`. An optimal six-symbol tag is `0,0,1,2,3,0,1,4,5,0`; read `0,1,5,6,7,8,12,16,17`. Addresses are zero-based, depth-first row order (all of row 0 then row 1 and so on). Tag 0 elsewhere. In fact there are sixteen proper colorings of the active spans with at most four colors, up to color relabeling; eight require 10 fixed bits, eight require 11. Extra tag symbols do not change the hard equal-span pairs. On the wheel, one wrong sign plus e flagged erasures and t wrong fresh bits requires distance r=2t+e+1; at r=1,2 the minimum alphabet is two, with universal banks of 5,8 bits respectively at that alphabet. At r≥4 no span tag works, even with feedback; the already published actual starts 1,155,929 and 21,957,961 have equal S and an unlike-label second-plane distance of exactly 3 under a shared possible sign report. This actual obstruction does not certify the fixed-bank minima on actual primes.

## Why the census gives the complete tradeoff

Two words with unlike labels can collide before the fresh answers exactly when their parity matches, their sign distance is at most two, and their tags match. For that pair write B for the set of its unequal second bits. A universal physical bank A succeeds exactly when |A∩B|≥r for every such pair. Necessity is overlap of the two error balls (erasing known addresses and splitting any remaining discrepancies between lie budgets); sufficiency is their disjointness. Color the spans, joining two distinct S when some pair with those spans has |B|<r. Equal-span obstructions are tested separately, and spans incident to no pair can be labeled arbitrarily. The guarded-allocation [block-mark idea](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) applies literally here: the compressed tag and the physical separating addresses are different data. A proper coloring only ensures the whole plane works; it does not give the cost of a fixed sub-bank.

The code enumerates every coloring once up to relabeling. For each, keep only inclusion-minimal surviving masks. For a trial bank A and an undercovered mask B choose q=r−|A∩B| new addresses in B\A and branch over every such subset. Every extension that can succeed contains one branch; stop when adding q would exceed the size budget, and memoize partial banks. The exact-span case removes all cross-span masks and gives the universal nine-bit lower bound once and for all. The standard wheel screen uses 3,5,7 on the eight endpoint offsets; larger primes cannot exhaust residues. This census concerns translated windows, not the prime-2 wall.

## Replay

Copy into Node.js. The generator lists 10,146 capped wheel words. Comparison pairs are grouped by true parity; no full noisy-report enumeration is needed for a universal fixed bank.

```js
function build(){
 const A=new Map();let len=0;
 function go(w,c,off){
  if(w.length===7){
   const P=w.map(x=>x&1).join(""), S=w.reduce((s,x)=>s+(x>>1),0);
   let a=w,h=-1,b=0,j=0,D="";
   while(a.length){if(j&&h<0&&a[0]>1)h=7-a.length;for(const x of a)b|=((x>>1)&1)<<j++;
    const d=a.slice(1).map((x,i)=>x-a[i]);D+=d.map(x=>1+Math.sign(x)).join("");a=d.map(Math.abs);}
   if(!A.has(P))A.set(P,[]);A.get(P).push({S,h,b,D,w});len++;return;}
  for(let x=1;x<=7;x++){if(c+(x>4)>2)continue;const o=[...off,off.at(-1)+2*x];if([3,5,7].some(p=>o.length>=p&&new Set(o.map(y=>y%p)).size===p))continue;go([...w,x],c+(x>4),o);}
 }
 go([],0,[0]);
 const pc=n=>{let c=0;while(n){n&=n-1;c++;}return c;};
 const M=Array.from({length:24},()=>Array(24).fill(29)),W=new Map(),masks=new Map();
 function close(a,b){let e=0;for(let i=0;i<a.length;i++)if(a[i]!==b[i]&&++e===3)return false;return true;}
 for(const F of A.values())for(let i=0;i<F.length;i++)for(let j=0;j<i;j++){
  let a=F[i],b=F[j];if(a.h===b.h||!close(a.D,b.D))continue;
  if(a.S>b.S)[a,b]=[b,a];
  const t=a.b^b.b,d=pc(t),k=a.S+":"+b.S;
  if(!masks.has(k))masks.set(k,new Set());masks.get(k).add(t);
  if(d<M[a.S][b.S]){M[a.S][b.S]=M[b.S][a.S]=d;W.set(k,[a,b]);}
 }
 return {M,W,masks,len,pc};
}
function colors(M,r,k,V){
 const C=Array(24).fill(-1),out=[];
 function go(i,used){if(i===V.length){out.push(C.slice());return;}
 const x=V[i];for(let j=0;j<Math.min(k,used+1);j++){
  if(V.slice(0,i).some(y=>C[y]===j&&M[x][y]<r))continue;
  C[x]=j;go(i+1,Math.max(used,j+1));C[x]=-1;
 }}
 if(V.every(x=>M[x][x]>=r))go(0,0);return out;
}
const V=[4,5,6,7,8,9,10,11,12,13];
function fixed(Masks,r,pc){
 let Q=[...new Set(Masks)].sort((a,b)=>pc(a)-pc(b)||a-b),R=[];
 for(const a of Q)if(!R.some(b=>(a&b)===b))R.push(a);
 function comb(a,n){if(n===0)return [0];if(pc(a)<n)return [];let b=a&-a;return [...comb(a^b,n),...comb(a^b,n-1).map(x=>x|b)];}
 let nodes=0;
 for(let k=r;k<=28;k++){
  const seen=new Set();
  function go(A){
   if(seen.has(A))return null;seen.add(A);nodes++;
   let m=null,min=Infinity,need=0;
   for(const B of R){const q=r-pc(A&B);if(q<1)continue;if(pc(A)+q>k)return null;
    const F=B&~A,p=pc(F);let t=1;for(let i=1;i<=q;i++)t=t*(p-i+1)/i;
    if(t<min){min=t;need=q;m=F;if(t===1)break;}
   }
   if(m===null)return A;
   for(const z of comb(m,need)){const a=go(A|z);if(a!==null)return a;}
   return null;
  }
  const a=go(0);if(a!==null)return {k,a,nodes,masks:R.length};
 }
}
const {M,masks,pc,len}=build();if(len!==10146)throw Error("wheel");
for(const [r,k,N,best] of [[1,2,8,5],[2,2,2,8],[3,4,16,10],[3,5,360,10],[3,6,1304,9]]){
 if(k<=4&&colors(M,r,k-1,V).length)throw Error("alphabet");
 const C=colors(M,r,k,V);if(C.length!==N)throw Error("color count");const D={};
 for(const c of C){const L=[];for(const [s,v] of masks){const [a,b]=s.split(":").map(Number);if(c[a]===c[b])L.push(...v);}const f=fixed(L,r,pc);D[f.k]=(D[f.k]||0)+1;}
 if(Math.min(...Object.keys(D).map(Number))!==best)throw Error("fixed optimum");
 if(r===3&&k===4&&(D[10]!==8||D[11]!==8))throw Error("distribution");
 console.log(r,k,D);
}
const same=[...masks].flatMap(([s,v])=>{const [a,b]=s.split(":");return a===b?[...v]:[]});
if(fixed(same,3,pc).k!==9||Math.min(...same.map(pc))!==3)throw Error("exact span");
for(const [tags,positions] of [
 [[0,0,1,2,0,3,1,2,0,3],[0,1,5,6,7,9,14,17,21,23]],
 [[0,0,1,2,3,0,1,4,5,0],[0,1,5,6,7,8,12,16,17]]]){
 const F=positions.reduce((x,i)=>x|(1<<i),0);
 for(const [s,v] of masks){const [a,b]=s.split(":").map(Number);if(tags[a-4]===tags[b-4]&&[...v].some(z=>pc(z&F)<3))throw Error("exhibited bank");}
}

```
