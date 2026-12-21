# Eight-append boxes from prime 11 at the local prime scale

The [fixed cap-81 million-prefix compiler](https://github.com/eliottcassidy2000/math/blob/dd7e4b0518a2842ce36bbd26e4467ef953cc008a/research/gilbreath-eight-appends-234-width638-shared-phase-tropical-compiler.md) begins at prefix 234. Before then, replace the common 81 by the largest of the next eight actual half-gaps. At every prefix from **31 (prime 137) through 233** the exact phase-interval test already certifies this full eight-dimensional cube. A second test lowers the starting point further: give each of the eight coordinates its own actual next-gap cap. Then **every prefix from 3 (prime 11) through 1,048,568** admits all eight positive gaps under their respective caps, wherever the next eight actual gaps are available. Only the short early interval needs the smaller coordinate caps; later prefixes are covered by the existing cap-81 theorem on its archived panel (use through prefix 1,048,568 to keep all eight actual cap observations inside that panel).

The two bounds are not equivalent. For early prefixes with large variation across the eight actual entering gaps, apply the same affine parity transport to eight different initial intervals. The single unresolved prefix from 3 to 233 is 28, ending at prime 113. Its coordinate caps are (7,2,3,1,5,1,3,3). Literal replay covers all 1,890 vectors. The previous three prefixes 0,1,2 really fail the coordinate-box property: at prefix zero the input (1,1,1,1,1,1,1,3) fails, at prefix one (1,1,1,1,1,1,3) fails at the seventh append, and at prefix two (1,1,1,1,1,1,1,3) fails. These are hypothetical alternate histories, not consecutive-prime counterexamples. This is a finite transfer with known future caps, not an analytic bound on those caps.

## Standalone early-panel replay

```js

function test(w,k,G,opt,start,cut){const bnd=(v,p)=>v+((v^p)&1);
 const n=1<<k, R=[];
 for(let p=0;p<n;p++){
  const a=Array.from({length:k},(_,j)=>bnd(start?.[j]??1,p>>j&1)),
    A=Array.from({length:k},(_,j)=>{let z=opt?.[j]??G;return z-((z^(p>>j))&1)});
  if(a.some((x,j)=>x>A[j]))continue;
  for(let b of w){let lo=b,hi=b;for(let j=0;j<k;j++){let l=a[j],h=A[j];a[j]=bnd(Math.max(0,l-hi,lo-h),(l^lo)&1);A[j]=Math.max(h-lo,hi-l);lo=l;hi=h;}}
  let max=0;
  for(let i=0;i<k;i++){max=Math.max(max,A[0]);for(let j=0;j<k-i-1;j++){let l=a[j],h=A[j],u=a[j+1],v=A[j+1];a[j]=bnd(Math.max(0,l-v,u-h),(l^u)&1);A[j]=Math.max(h-u,v-l);}}
  if(max>1)R.push([p,max]);
 }
 return R;
}

const s=new Uint8Array(1800),P=[];
for(let i=2;i*i<1800;i++)if(!s[i])for(let j=i*i;j<1800;j+=i)s[j]=1;
for(let i=3;i<1800;i+=2)if(!s[i])P.push(i);
if(P[3]!==11||P[28]!==113||P[31]!==137||P[234]!==1487)throw Error("index");
const G=P.slice(1).map((p,i)=>(p-P[i])/2),d=[];
let cubeLast=-1, unresolved=[];
function direct(d,k,cap){
 if(k===8)return 1;
 let t=0;
 for(let x=1;x<=cap[k];x++){
  const e=[x];for(let q of d){x=Math.abs(x-q);e.push(x);}
  // Repeat loop with the entering value, not the folded height.
  const entered=e[0];if(e.at(-1)>1)throw Error("literal failure");
  t+=direct(e,k+1,cap);x=entered;
 }
 return t;
}
for(let n=1;n<=233;n++){
 let x=G[n-1];for(let i=0;i<n;i++){let y=d[i]??0;d[i]=x;x=Math.abs(x-y);}
 const cap=G.slice(n,n+8),g=Math.max(...cap);if(g>81)throw Error("cap");
 if(test(d,8,g).length)cubeLast=n;
 if(n>=3&&test(d,8,81,cap).length){
  unresolved.push(n);if(n!==28||direct(d,0,cap)!==1890)throw Error("short replay");
 }
}
if(cubeLast!==30||unresolved.join()!=="28")throw Error("frontier");
```
