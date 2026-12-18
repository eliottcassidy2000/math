# The strict width-seven collision needs a half-gap of 35, or 55 with prime wheels

The gap-16 question has a uniform negative answer, not just an exclusion on one extremizer. If two seven-gap windows have equal first/last gaps, equal spans, equal first three offset moments, and the same **strict** comparison tape but different apices, the largest of their fourteen half-gaps is at least **35**. If both boards must be prime-wheel admissible (even at separate translations), the bound is **55**. Requiring a single common translation to pass the wheels does not increase 55. These caps are sharp on integer templates.

* **35, without wheels:** (0,15,50,58,81,84,103,116) versus (0,15,49,60,78,86,103,116), apices 3 and 1.
* **55, jointly admissible:** (0,26,57,68,123,125,165,195) versus (0,26,53,75,113,132,165,195), apices 1 and 3.

There are three minimizing pairs up to reflection at cap 35 and two at cap 55, the latter the same for separate admissibility and joint admissibility. Consequently no strict collision of this form can occur anywhere on a cap-16 tape, independently of its length and whether 16 denotes ordinary gaps or half-gaps. For actual odd primes above 11, such a collision would need an ordinary gap of at least 110. Neither witness is asserted to be an actual prime window.

## Exact cap argument and replay

Use the [strict minimum span parametrization](https://github.com/eliottcassidy2000/math/blob/cc90bae63cbb43bc5541a7740f21b88a4a741030/research/gilbreath-width-seven-strict-minimum-span-113.md). In the sorted centered quartet (which is four times the centered offsets), take parameters i<j<k of common parity. The internal half-gaps are (i+j)/2, (k−j)/2, (j−i)/2. Hence a putative cap K gives i+j≤2K and k−j≤2K. Strictness excludes the symmetric zero-product case, and global reflection lets all parameters be positive. Group by squared norm, product, mod-4 translation class, and internal sign tape. For a pair of shapes, the shared first offset f, alignment e, penultimate l, and last gap h run over just the ranges set by their four exterior gaps. The first six gaps already have a common strict tape as a necessary condition. All primes above 13 are unnecessary for two lists with at most 12 distinct offsets in their union.

```js
const K=55,B=new Map(),shapes=[];
function sig(a){
 let u=a.slice(1).map((x,i)=>x-a[i]),r=0;
 while(u.length>1){
  const v=[];for(let i=1;i<u.length;i++){
   const d=u[i]-u[i-1];if(!d)return [-1,0];r=3*r+1+Math.sign(d);v.push(Math.abs(d));
  }u=v;
 }return [r,u[0]];
}
const gap=a=>Math.max(...a.slice(1).map((x,i)=>x-a[i]));
for(let i=1;i<K;i++)for(let j=i+2;j<=2*K-i;j+=2)for(let k=j+2;k<=j+2*K;k+=2){
 const a=[-i-j-k,i+j-k,i-j+k,-i+j+k],g=sig(a);
 if(g[0]<0)continue;
 const key=[i*i+j*j+k*k,i*j*k,a[0]&3,g[0]].join(),r=B.get(key);
 if(!r){B.set(key,[a]);continue;}
 for(const c of r){const h=Math.min(a[0],c[0]);
  shapes.push([a.map(x=>(x-h)/4),c.map(x=>(x-h)/4)]);
 }r.push(a);
}
const p=[3,5,7,11,13],pass=a=>p.every(r=>new Set(a.map(x=>x%r)).size<r);
const best=[K+1,K+1,K+1],count=[0,0,0];
for(const [u,v] of shapes){
 const L=Math.max(u[0],v[0]),R=Math.min(u[3],v[3]),M=Math.max(u[3],v[3]);
 for(let f=1;f<=K;f++)for(let e=f+1;e<=f+K-L;e++)for(let l=e+M+1;l<=e+R+K;l++){
  const X=[0,f,...u.map(x=>x+e),l],Y=[0,f,...v.map(x=>x+e),l],g=sig(X),h=sig(Y);
  if(g[0]<0||g[0]!==h[0])continue;
  for(let t=1;t<=K;t++){
   const A=[...X,l+t],B=[...Y,l+t],q=Math.max(gap(A),gap(B));
   if(q>Math.max(...best))continue;
   const a=sig(A),b=sig(B);
   if(a[0]<0||a[0]!==b[0]||a[1]===b[1])continue;
   const separate=pass(A)&&pass(B);
   for(let i=0;i<3;i++)if([true,separate,separate&&pass([...A,...B])][i]&&q<=best[i]){
    if(q<best[i]){best[i]=q;count[i]=0;}count[i]++;
   }
  }
 }
}
if(best.join()!=="35,55,55"||count.join()!=="3,2,2")throw Error(JSON.stringify({best,count}));
```
