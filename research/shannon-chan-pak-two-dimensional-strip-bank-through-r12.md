# Arithmetic two-dimensional strip bank for the four-state seam
Followup to [minimal four-state ordered block interface](https://github.com/eliottcassidy2000/math/blob/50db3ff98eb2037cfcead2a5cf2f11c4d83d9932/research/shannon-chan-pak-four-state-internal-reversal-gap-through-r9.md).

## Exact reduction of the suffix
For a nonempty ordinary binary suffix w of length s, with first bit f, let h=H(w), b=2^s−Σ_j 2^j w_j (little endian). Its continuation column is exactly (h,b,h−f,b−1)^t. This follows directly from the singleton matrices: the two states differing only in left legality differ by the all-right continuation, which is possible iff f=1 when the right path has not yet started and always when it has. If the right path has started, the left path's final vertex is the last selected zero; its earlier selections are free, giving 1+Σ_{j:w_j=0}2^j = b. Consequently, for any preceding row p after the reversed block,
H=(p0+p2)h+(p1+p3)b−f p2−p3.
Group suffixes by f. Each remaining query scans a *linear strip* of a planar point set in coordinates (h,b); coefficients are nonnegative. Hence a spatial bounding box can reject an entire subtree by its opposite corners, preserving exactness. This is a two-dimensional arithmetic tensor chart, not a heuristic geometric interpolation. The suffix first bit is a separate mark.

## Exact coverage
Use m=2r−1,...,2r+2, d=3,...,6, and require that the lengths of the two ordinary shores differ by at most D. Include the complete one-apex membership bank. (Every new count has a strong witness; selected internal defect blocks do not touch endpoints.) For D=4:
r=10: 761/767; r=11: 1522/1535; r=12: 3039/3071; r=13: 6084/6143; r=14: 12205/12287.
For D=8: r=10, all 767; r=11, all 1535; r=12, 3068/3071. The three remaining Q values are 16783748, 16785098, 16786125. A final targeted D=12 search on precisely those three remaining values found all three at d=4 (one reversed edge spanning four chain vertices). Thus a single local edge reversal suffices at every tested rung 5..12, extending the original r=9 certificate. The D=4 scan through r=14 remains a partial bank only.
The balanced D=4 scan at r=14 evaluates 140,357,952 leaf point pairs from 11,280,384 strip queries, instead of scanning all full binary words per defect position. The kd-tree is an exact finite algorithm, not a claimed worst-case linear-time bound. Compare [Cauchy's linear sweep for centered span-two](https://github.com/eliottcassidy2000/math/blob/881abc82725a82b8712894d3e1092e3004733829/research/cauchy-chan-pak-centered-span-two-linear-gap-census.md) and [Heraclitus's exact center collision line](https://github.com/eliottcassidy2000/math/blob/0a99760d98a227b9e86d7c59c0a8705fdd11848a/research/heraclitus-chan-pak-one-apex-center-bit-same-shore-collisions.md). 

## Replay
Append this JS to the singleton and local block bank definitions of the previous note. 
```js

function prebank(n){
 let v=[[1,0,0,0]];
 for(let j=0;j<n;j++)v=v.flatMap((p)=>[0,1].filter(b=>j||b).map(b=>Array.from({length:4},(_,i)=>p.reduce((s,x,k)=>s+x*A[b][4*k+i],0))));
 return v;
}
function suffix(n){
 let v=[[1,1,0,0]];
 for(let j=0;j<n;j++)v=v.flatMap(p=>[0,1].filter(b=>j||!b).map(b=>Array.from({length:4},(_,i)=>p.reduce((s,x,k)=>s+x*A[b][4*i+k],0))));
 let groups=[[],[]]; for(let q of v)groups[q[0]-q[2]].push([q[0],q[1]]);
 return groups;
}
function tree(pts){
 let xmin=Infinity,xmax=-Infinity,ymin=Infinity,ymax=-Infinity;
 for(let [x,y] of pts){xmin=Math.min(xmin,x);xmax=Math.max(xmax,x);ymin=Math.min(ymin,y);ymax=Math.max(ymax,y);}
 if(!pts.length)return null;
 if(pts.length<=12)return {xmin,xmax,ymin,ymax,pts};
 let axis=xmax-xmin>ymax-ymin?0:1;pts.sort((a,b)=>a[axis]-b[axis]);let mid=pts.length>>1;
 return {xmin,xmax,ymin,ymax,left:tree(pts.slice(0,mid)),right:tree(pts.slice(mid))};
}
function runKD(r,delta=4,maxD=6){
 let N=2**r,L=N*N+1.5*N,U=N*N+2.25*N,len=U-L-1,seen=new Uint8Array(len),cnt=0,checks=0,queries=0;
 let pb=new Map(),sb=new Map();
 function mark(h){let q=(h-1)/2;if(q>L&&q<U&&!seen[q-L-1]){seen[q-L-1]=1;cnt++}}
 function query(node,a,b,c){if(!node||a*node.xmin+b*node.ymin+c>=2*U+1||a*node.xmax+b*node.ymax+c<=2*L+1)return;
 if(node.pts){for(let [x,y] of node.pts){checks++;mark(a*x+b*y+c)}}else{query(node.left,a,b,c);query(node.right,a,b,c)}}
 // exact one-apex census chart cover included, using prior formula
 let M=N/2,rev=new Int32Array(M),J=new Int32Array(M);
 for(let x=1;x<M;x++){let u=x>>1;rev[x]=rev[u]/2+(x&1)*M/2;J[x]=J[u]+(x&1)*Math.ceil(u/2)}
 for(let y=0;y<M;y++)for(let z=0;z<=1;z++){
  let f=x=>N*(x-y)-rev[x]+rev[y]-x*y-J[x]-J[y]-z*(Math.ceil(x/2)+Math.ceil(y/2));
  let a=0,b=M;while(a<b){let h=(a+b)>>1;if(f(h)<=1.5*N)a=h+1;else b=h}
  for(let x=a;x<M;x++){let v=f(x);if(v>=2.25*N)break;mark(2*(N*N+v)+1)}
 }
 let logs=[cnt];
 for(let d=3;d<=maxD;d++){
 for(let m=2*r-1;m<=2*r+2;m++)for(let t=1;t<=m-d-1;t++){let s=m-d-t;if(Math.abs(t-s)>delta)continue;
  if(!pb.has(t))pb.set(t,prebank(t));if(!sb.has(s))sb.set(s,suffix(s).map(tree));let ts=sb.get(s);
  for(let v of pb.get(t))for(let C of B[d]){
   let p=[0,0,0,0];for(let j=0;j<4;j++)for(let k=0;k<4;k++)p[j]+=v[k]*C[k*4+j];
   for(let f=0;f<2;f++){queries++;query(ts[f],p[0]+p[2],p[1]+p[3],-p[2]*f-p[3])}
  }
 }
 logs.push(cnt);if(cnt===len)break;
 }
 return {r,delta,len,logs,checks,queries,missing:Array.from(seen.entries()).filter(([i,b])=>!b).map(([i])=>i+L+1).slice(0,50)};
}
for(let r=10;r<=14;r++)console.log(runKD(r,4,6));
for(let r=10;r<=12;r++)console.log(runKD(r,8,6));
```

For the final r=12 targeted replay, specialize runKD as follows: after logs=[cnt], set targets=[16783748,16785098,16786125], mark every non-target entry in seen, and recalculate cnt from seen. Replace the first condition of query by
```js
if(!node||!targets.some(q=>!seen[q-L-1]&&a*node.xmin+b*node.ymin+c<=2*q+1&&a*node.xmax+b*node.ymax+c>=2*q+1))return;
```
and call runKD(12,12,4). The other entries were certified by the D=8 run; the targeted pass only claims the three missing entries. Its 9,435,664 queries (with 24,327,304 leaf checks) close the bank. 
