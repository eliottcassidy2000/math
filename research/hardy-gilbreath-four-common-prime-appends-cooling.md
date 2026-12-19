# Untouched Gilbreath windows with four shared real appends

[Littlewood found two shared actual successor gaps](https://github.com/eliottcassidy2000/math/blob/d20049b012f357b700bd0785e584e22bea99e75c/research/littlewood-gilbreath-untouched-window-cooling-alias.md#stronger-actual-matches-mod-4-histogram-and-two-equal-real-pulses). Here are two extensions. First cooling is the zero-based index of an old hot height (>=2) whose newly computed height is at most one; dash means no such site.

* At 4,172,573 and 3,690,623 the length-seven fronts are (6,1,1,0,2,1,0) and (2,1,1,0,6,1,0). The actual shared half-gaps are 3,21,3,6. First-cooling pairs are (4,0), (–,–), (1,1), (3,8). The second and third reports match, but the fourth splits again. The fourth new maximum is 15 in both. Thus an intermediate matching observation is not an absorbing state of the observer.
* At 5,164,741 and 1,062,949 the length-ten fronts are (1,7,2,1,1,6,2,1,2,1) and (1,7,6,1,1,2,2,1,2,1). The shared actual half-gaps are 14,1,5; first-cooling pairs are (8,2), (1,1), (4,7). Even the successive pairs of new maxima all agree: 14, 13, 9. In this pair the first two old heights agree too.

Both pairs preserve the entire old mod-4 row, old hot mask, old maximum, old histogram, and old apex, changing just two old cells. There are no omissions in any of the four windows. These are local front witnesses, not counterexamples or paired states for the full wall anchored at prime 2. No minimality claim.

```js
const W=[[[4172479,4172489,4172513,4172521,4172537,4172551,4172561,4172573,4172579,4172621,4172627,4172639],[3690553,3690571,3690587,3690607,3690611,3690613,3690619,3690623,3690629,3690671,3690677,3690689]],[[5164603,5164609,5164619,5164657,5164669,5164699,5164703,5164717,5164723,5164739,5164741,5164769,5164771,5164781],[1062847,1062869,1062871,1062877,1062881,1062907,1062911,1062913,1062931,1062947,1062949,1062977,1062979,1062989]]];
const rows=[[[3,4,0,5,3,5],[21,-1,-1,6,21,21],[3,1,1,5,18,18],[6,3,8,5,15,15]],[[14,8,2,5,14,14],[1,1,1,5,13,13],[5,4,7,5,9,9]]];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
function add(a,h){const b=[h];for(const x of a)b.push(h=Math.abs(h-x));return b}
const first=(a,b)=>a.findIndex((x,i)=>x>=2&&b[i+1]<=1);
for(let t=0;t<W.length;t++){
 const [u,v]=W[t],n=u.length-1-rows[t].length;
 for(const a of [u,v])for(let i=0;i<a.length;i++){
  if(!prime(a[i]))throw Error("prime");
  if(i)for(let q=a[i-1]+1;q<a[i];q++)if(prime(q))throw Error("omission");
 }
 const fold=a=>{let x=[];for(let i=1;i<=n;i++)x=add(x,(a[i]-a[i-1])/2);return x};
 let a=fold(u),b=fold(v);
 if(a.some((x,i)=>(x-b[i])%4||(x>=2)!==(b[i]>=2))
 ||[...a].sort().join()!==[...b].sort().join()
 ||a.at(-1)!==b.at(-1)||a.filter((x,i)=>x!==b[i]).length!==2)throw Error("old");
 for(let k=0;k<rows[t].length;k++){
  const j=n+k+1,h=(u[j]-u[j-1])/2;
  if(h!==(v[j]-v[j-1])/2)throw Error("pulses");
  const A=add(a,h),B=add(b,h),get=[h,first(a,A),first(b,B),A.filter((x,i)=>x!==B[i]).length,Math.max(...A),Math.max(...B)];
  if(get.join()!==rows[t][k].join())throw Error("replay");
  a=A;b=B;
 }
}
```
