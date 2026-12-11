# Exact site-edit bound for an odd-time seam with bounded face length

Fix the off-seam rotations in the [odd-time Rule 30 board](https://github.com/eliottcassidy2000/math/blob/8f3205410b03711a692724e89d328bd1e2893440/05-knowledge/results/hardy_rule30_odd_time_unique_one_row_genus_20261211.md) with odd \(h\ge5\) and even spatial width \(w=2n\ge4\). Measure edits by the number of seam sites whose cyclic order differs from the unique minimum-genus row. Require every face to wind zero times and have physical length at most \(4m\), for integer \(m\ge2\).

**The exact minimum number of site edits is**
\[
 2\left\lceil\frac{n}{m-1}\right\rceil .
\]
It is attained at the minimum possible winding-free genus \(g_0+1\). Invariance under a spatial translation subgroup of order \(t\) in the pair cycle gives the exact replacement
\[
 2t\left\lceil\frac{n/t}{m-1}\right\rceil.
\]
This is a bound for arbitrary legal seam rotations, not just for the two-state splice family used to attain it.

## Why a long unedited run is expensive

In the optimum the negative short track runs at even sites by steps of \(-2\), and the positive short track runs at odd sites by steps of \(+2\), in each case with physical length two. If no even site was edited, then the negative track is still a winding face, so there must be an even edit. Likewise there must be an odd edit.

Take consecutive edited even sites at circular distance \(g\) in pair units, in the direction of the negative track. From the outgoing short dart at the first edited site, all internal successors on that track are unchanged, so there are \(g\) consecutive short steps, of physical length \(2g\) and total displacement \(-2g\). A zero-winding face must return with displacement \(+2g\). Each physical segment is at least as long as the magnitude of its displacement, and equality with positive displacement is possible only for a positive short. The return begins at an even site, where there is no positive short, so its length exceeds \(2g\). This proves a face length \(>4g\), including a run around the full ring if only one even site was edited. Consequently \(g\le m-1\). The same argument with directions reversed holds on the odd track. Summing cyclic gaps enforces the displayed edit lower bound for each parity individually.

For attainment select \(\lceil n/(m-1)\rceil\) cells with gaps as equal as possible, then use the [paired winding splice](https://github.com/eliottcassidy2000/math/blob/394f9247a532e25fe4def811b312e2f430924026/05-knowledge/results/nemenyi_rule30_odd_time_one_handle_winding_cut_20261211.md) there. One selected cell changes two sites. The splice has one nonsquare face of length \(4(g+1)\) per gap, so it achieves the length cap at genus \(g_0+1\). Under the subgroup, edit positions on each parity repeat with period \(n/t\); the same gap proof counts minimum edits in one period and repeating the balanced splice attains this bound.

## Sheared covers and exact counting inside the splice family

In [Hardy's sheared cover of index \(d\)](https://github.com/eliottcassidy2000/math/blob/5cb14c850ec9e6a714bec75ca595be53bd3e0450/05-knowledge/results/hardy_rule30_odd_time_sheared_cover_winding_tradeoff_20261211.md), let \(r\) be the order of the spatial base period in the deck group. The \(d/r\) independent rings have \(n=wr/2\) pairs each. A chosen subgroup \(K\) acts on the rings; let \(t\) be the order of its intersection with the cyclic spatial subgroup. Each ring stabilizer translates by a subgroup of order \(t\) on pair indices. An invariant repair is specified by one period on a representative of each ring orbit and propagated by \(K\). All deck translates preserve spatial parity and the two local arrays, and the representative's periodicity makes the propagation unambiguous. Hence the full edit minimum is
\[
 \frac{2dt}{r}\left\lceil\frac{wr/(2t)}{m-1}\right\rceil .
\]
It is attained at genus \(1+dw(h+1)/4\), which is the minimum at winding budget zero. The argument extends the subgroup point of view from [Heraclitus's winding-budget law](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_rule30_subgroup_invariant_winding_budget_exact_genus_20261211.md) to a different constraint, the physical length of every face on odd-time rings.

In the paired splice family alone the count of minimal-edit labelled patterns for a representative ring is
\[
 \frac{p}{k}[z^p](z+\cdots+z^{m-1})^k,\qquad p=n/t,\quad k=\lceil p/(m-1)\rceil .
\]
Mark one of the \(k\) selected cells, choose its position in \(p\) ways, and list the \(k\) gaps around the period. Patterns on distinct ring orbits are independent. This does not classify all minimizers outside the splice family.

## Replay

Direct compressed face tracing checks 777,600 two-site trials, 5,000 additional sparse arbitrary rows, and 1,278 cap-and-period constructions.

```js
console.log((()=>{


const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]];
const dx=[0,1,-1,0,-1,1],dy=[1,1,1,-1,-1,-1],mod=(x,n)=>(x%n+n)%n;
function paths(t,d){
 let x=t,y=0,a=d,l=0;
 do{x+=dx[a];y+=dy[a];a=(a+3)%6;l++;if(y)a=R[mod(x,2)+2*mod(y-(y>0?1:0),2)][a];}while(y&&l<=4);
 if(y)throw Error("path");return [x-t,a,l];
}
function full(w,h,T){
 let f=0, seen=new Uint8Array(6*w*h);
 const id=(x,y,d)=>6*(x+w*y)+d;
 for(let x=0;x<w;x++)for(let y=0;y<h;y++)for(let a=0;a<6;a++){
  let u=x,v=y,b=a,i=id(x,y,a);if(seen[i])continue;
  let count=0;
  do{seen[i]=1;count++;u=mod(u+dx[b],w);v=mod(v+dy[b],h);
  b=(v===h-1?T[u]:R[u%2+2*(v%2)])[(b+3)%6];i=id(u,v,b);}while(!seen[i]);
  if(i!==id(x,y,a))throw Error("bad permutation");f++;
 }
 return 1+w*h-f/2;
}

const target=[[3,2,0,4,5,1],[3,0,1,5,2,4]];
function seam(T){
 let w=T.length,F=T.flatMap((r,i)=>r.map((_,j)=>{
  const [dx,a]=paths(i,j), x=mod(i+dx,w);return 6*x+T[x][a];
 }));
 let seen=new Uint8Array(F.length),c=0;
 for(let i=0;i<F.length;i++)if(!seen[i]){
  c++;let j=i;do{seen[j]=1;j=F[j];}while(j!==i);
 }
 return (7*w/2+2-c)/2;
}

const A=[[1,3,0,4,5,2],[2,0,3,5,1,4]];
function lengths(T){
 const w=T.length, seen=new Uint8Array(6*w), out=[];
 for(let x=0;x<w;x++)for(let d=0;d<6;d++){
  const id=6*x+d;
  if(seen[id])continue;
  let y=x,b=d,len=0;
  do{
   const j=6*mod(y,w)+b;
   if(seen[j])throw Error("collision");
   seen[j]=1;
   const [dx,a,l]=paths(y,b);y+=dx;len+=l;b=T[mod(y,w)][a];
  }while(6*mod(y,w)+b!==id);
  out.push([len,(y-x)/w]);
 }
 return out.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
}

let min=0,patterns=0,random=0;
const Rots=[];
function perm(a,b){if(!b.length){let v=[];for(let i=0;i<6;i++)v[a[i]]=a[(i+1)%6];Rots.push(v);return;}for(let i=0;i<b.length;i++)perm(a.concat(b[i]),b.filter((_,j)=>i!==j));}
perm([0],[1,2,3,4,5]);
function check(T){
 const out=lengths(T);
 if(out.some(z=>z[1]))return;
 const M=Math.max(...out.map(z=>z[0])),m=Math.ceil(M/4),n=T.length/2;
 const changed=T.map((r,i)=>String(r)!==String(target[i%2]));
 if(m<2||changed.filter((x,i)=>x&&i%2===0).length<Math.ceil(n/(m-1))||
         changed.filter((x,i)=>x&&i%2===1).length<Math.ceil(n/(m-1)))throw Error("lower bound");
}
for(let n=2;n<=5;n++)for(let i=0;i<2*n;i+=2)for(let j=1;j<2*n;j+=2)
for(const a of Rots)for(const b of Rots){
 const T=Array.from({length:2*n},(_,k)=>k===i?a:k===j?b:target[k%2]);
 check(T);min++;
}
for(let n=2;n<=24;n++)for(let t=1;t<=n;t++)if(n%t===0)
for(let m=2;m<=n+2;m++){
 const p=n/t,k=Math.ceil(p/(m-1));
 const S=new Set(Array.from({length:k},(_,j)=>Math.floor(j*p/k)));
 const T=Array.from({length:n},(_,j)=>S.has(j%p)?A:target).flat();
 const out=lengths(T);
 if(out.some(([l,z])=>z||l>4*m)||seam(T)!==1||
     T.filter((r,i)=>String(r)!==String(target[i%2])).length!==2*t*k)
     throw Error("attainment");
 patterns++;
}
let u=7353124;
for(let i=0;i<5000;i++){
 const n=2+i%11;
 const T=Array.from({length:2*n},(_,j)=>{u=(Math.imul(u,1664525)+1013904223)>>>0;return u%5===0?Rots[(u>>>4)%120]:target[j%2];});
 check(T);random++;
}
return {min,patterns,random};
})());
```
