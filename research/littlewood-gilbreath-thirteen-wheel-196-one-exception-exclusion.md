# A 196-row crown needs at least two exceptional coordinates

In the thirteen-wheel two-directed-difference compiler, no 196-row family has the same named low/high degree pair on twelve or more coordinates. This does not change the unrestricted **166–196** bracket. It strengthens the [constant-profile result](https://github.com/eliottcassidy2000/math/blob/31b4b5b6a413fe3b91b931c030f2263b16bc0c9a/research/littlewood-gilbreath-thirteen-wheel-196-regular-profile-exclusion.md), using the inverse low-side shadow caps from that proof. It is not a statement about actual prime gaps.

## Keeping the exceptional name separate

Write p=(u,v) for each of twelve identical degree marks and q for the different mark. There are 66 pairs of type p,p and 12 of type p,q. Compute admissible overlap lists for the two types, in both original and complement views. The incident degree test at a p name has eleven contributions of the first type and one of the second; at q all twelve contributions have the second type. The previous [high-side shadow surplus](https://github.com/eliottcassidy2000/math/blob/23701cc2fe947ab11f8b168e3f2cea5a05d07edb/research/gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md) leaves 195 such profiles. The inverse low-side caps for slices 00, 10+01, 11, combined with high-side bills, reduce this to 31.

The pair inventory gives further necessary inequalities. Let D=6x−U and E=V−7y. The total low overlap lies between 15x−5D and 15x−5D+floor(3D/2); the total high overlap lies between 21y+7E and 21y+7E+floor(3E/2). These follow from each row's binomial pair count. The analogous per-name overlap rectangles are [5u−D,5u] and [6v,6v+E]. For each direction with integer components −3 through 3, maximize the corresponding linear functional of the two overlaps over each pair's admissible list. If the summed support is below the minimum on the required rectangle, reject. Do this globally and separately on each star. All of these are relaxations: no assumption of independently realizable overlaps is needed.

Exactly one one-exception profile passes: x=y=98, p=(40,58), q=(98,0). In particular, the exceptional coordinate lies in **every** low row. Delete it from those rows. The remaining 98 rows on twelve coordinates still have the two directed differences at least two, have size at most five, and have total deficit ten from size five: originally U=12·40+98=578. Each row's shadow costs w/C(12,w−1) in the maximal-chain sum. In units of 1/990 this is at least 10+8(5−w), for every w=2,…,5. These 98 rows would cost at least 980+80=1060 units, more than the available 990. This excludes the last profile.

The ordinary charge for deleting one extra named element uses C(11,w−1−t) in the denominator, where t is the number of named elements *after* deletion. The inverse-A coefficients (44,140,50) use that convention and do not depend on giving weight-seven rows any surplus in the single-name B slices.

## Exact replay
```js


function C(n,k){if(k<0||n<k)return 0;let r=1;for(let j=1;j<=k;j++)r=r*(n-j+1)/j;return r;}function K(m,j,q){let s=0;for(;m&&j;j--){while(C(q,j)>m)q--;m-=C(q,j);s+=C(q,j-1);q--;}return s;}
const K8=Array.from({length:1288},(_,i)=>K(i,8,13)),A=Array.from({length:793},(_,i)=>K(i,7,12)),B=Array.from({length:496},(_,i)=>K(i,8,12));
function bounds(x,y,i){const a=6*x-5*i;if(a>792||5*i>495)return null;return [Math.max(0,Math.ceil((A[a]+7*y-924)/6)),Math.min(y,Math.floor((792-Math.max(a,B[5*i]))/6))];}
function test(x,y,s1,s2,P){
 const zx=Math.floor((1144-6*x)/2),zy=Math.floor((1144-6*y)/2); P=P.filter(([i,j])=>i<=84+zx&&x-i<=132+zx&&y-j<=84+zy&&j<=132+zy);if(!P.length)return null;const I=P.map(a=>a[0]),J=P.map(a=>a[1]),mi=Math.min(...I),Mi=Math.max(...I),mj=Math.min(...J),Mj=Math.max(...J);
 const highX=6*x-Math.max(0,x-182),lowY=7*y+Math.max(0,y-182),L=6*x-Math.min(s2,4*Math.floor((1144-6*x)/2)),H=7*y+Math.min(s1,4*Math.floor((1144-6*y)/2));
 if(13*mi>highX||13*Mi<L||13*mj>H||13*Mj<lowY)return null;
 return [x,y,P,L,highX,lowY,H];
}
function frontier(t){
 const W=[];
 for(let x=0;x<=188;x++){const y=t-x;if(y<x||y>188)continue;
  const s1=1716-K8[6*x]-7*y,s2=1716-K8[6*y]-7*x;if(s1<0||s2<0)continue;
  const P=[];for(let i=0;i<=x;i++){const r=bounds(x,y,i);if(!r)continue;for(let j=r[0];j<=r[1];j++){const z=bounds(y,x,y-j);if(z&&x-i>=z[0]&&x-i<=z[1])P.push([i,j]);}}
  const R=test(x,y,s1,s2,P);if(R)W.push(R);
 }
 return W;
}



const H=(r,m)=>Array.from({length:C(11,r)+1},(_,n)=>K(n,11-r,11));
const V5=H(5),V4=H(4),V3=H(3);
function ck(x,y,i,j,k,l,a,b){
 const A0=6*x-5*(i+k)+4*a, B0=7*y-6*(j+l)+5*b;
 if(A0>=V5.length||V5[A0]+B0>462)return false;
 const A1=5*i-4*a,A2=5*k-4*a,B1=6*j-5*b,B2=6*l-5*b;
 return A1<V4.length&&A2<V4.length&&Math.max(A0,V4[A1])+B1<=462&&Math.max(A0,V4[A2])+B2<=462&&Math.max(A1,A2,V3[4*a]??Infinity)+Math.ceil(30*b/7)<=330;
}
function choices(x,y,[i,j],[k,l]){
 const Z=[];
 for(let a=Math.max(0,i+k-x);a<=Math.min(i,k);a++)for(let b=Math.max(0,j+l-y);b<=Math.min(j,l);b++)
 if(ck(x,y,i,j,k,l,a,b)&&ck(y,x,y-j,x-i,y-l,x-k,y-j-l+b,x-i-k+a))Z.push([a,b]);
 return Z;
}

function sweep(x,y,P,L0,U0,V0,W0){
 const B=P.map(u=>P.map(v=>choices(x,y,u,v)));
 let leaves=0,good=[];
  const S=[],dead=new Set;
  function dfs(L,n,u,v){
   if(n===0){
    if(u<L0||u>U0||v<V0||v>W0)return false;const U=u,V=v;
    leaves++;
    for(let i=0;i<13;i++){
     let p=S[i],a=0,b=0,c=0,d=0;
     for(let j=0;j<13;j++)if(i!==j){
      const Z=B[p][S[j]],A=Z.map(z=>z[0]),H=Z.map(z=>z[1]);
      a+=Math.min(...A);b+=Math.max(...A);c+=Math.min(...H);d+=Math.max(...H);
     }
     if(a>5*P[p][0]||b<5*P[p][0]-(6*x-U)||c>6*P[p][1]+V-7*y||d<6*P[p][1])return true;
    }
    good.push([x,y,U,V,S.map(p=>P[p])]);return true;
   }
   if(!L.length||u+n*P[L[0]][0]>U0||u+n*P[L.at(-1)][0]<L0)return false;
   const H=L.map(p=>P[p][1]);
   if(v+n*Math.min(...H)>W0||v+n*Math.max(...H)<V0)return false;
   const key=[n,u,v,...L].join(',');
   if(dead.has(key))return false;
   let any=false;
   L.forEach((p,k)=>{S.push(p);if(dfs(L.slice(k).filter(q=>B[p][q].length),
      n-1,u+P[p][0],v+P[p][1]))any=true;S.pop();});
   if(!any)dead.add(key);
   return any;
  }
  dfs(P.map((_,i)=>i),13,0,0);
 return [leaves,good];
}

const maxInv=(V,z)=>{let l=-1,h=V.length;while(l+1<h){let m=(l+h)>>1;if(V[m]<=z)l=m;else h=m}return l};
const vecCache=new Map; function billF(x,y,U,V,R){
 const dx=6*x-U,dy=V-7*y;
 const target=[0,1].flatMap(_=>[]);
 // A slices were lifted to ranks 5-|s|. Minimum per unit of missing weight,
 // summed over pairs, is attained at weight five in each slice by symmetry.
 const a0=[],a1=[],a3=[];
 for(let w=3;w<=6;w++){
   const N0=C(13-w,2),N1=w*(13-w),N2=C(w,2);
   a0[w]=N0*(w*C(11,5)/C(11,w-1)-6)+N1*(C(11,5)/C(11,w-1)-1);
   a1[w]=N1*((w-1)*C(11,4)/C(11,w-2)-5)+N2*2*(C(11,4)/C(11,w-2)-1);
   a3[w]=N2*((w-2)*C(11,3)/C(11,w-3)-4);
 }
 const coeff=[a0,a1,a3].map(T=>Math.min(...[3,4,5].map(w=>T[w]/(6-w))));
 const tested=[1,2,3,4,5,6,7,8,15,16,23,24,31];
 const y1=[],y2=[];for(let j=0;j<13;j++){y1.push(0);y2.push(0)}
 const sum=Array(tested.length).fill(0);
 for(let i=0;i<13;i++)for(let j=i+1;j<13;j++){
 const [u,s]=R[i],[v,t]=R[j],key=[x,y,u,s,v,t].join(); if(vecCache.has(key)){const z=vecCache.get(key);if(!z)return false;for(let k=0;k<tested.length;k++)sum[k]+=z[k];continue;}const Z=choices(x,y,R[i],R[j]);
 const S=Z.map(([a,b])=>{
 const A0=6*x-5*(u+v)+4*a,A1=5*u-4*a,A2=5*v-4*a,A3=4*a;
 const B0=7*y-6*(s+t)+5*b,B1=6*s-5*b,B2=6*t-5*b,B3=30*b/7;
 const lim0=Math.min(maxInv(V5,462-B0),462-B1,462-B2);
 const lim1=Math.min(maxInv(V4,462-B1),330-Math.ceil(B3));
 const lim2=Math.min(maxInv(V4,462-B2),330-Math.ceil(B3));
 const lim3=maxInv(V3,330-Math.ceil(B3));
 const [b0,b1,b2,b3]=[462-V5[A0]-B0,462-Math.max(A0,V4[A1])-B1,462-Math.max(A0,V4[A2])-B2,330-Math.max(A1,A2,V3[A3])-B3];
 return [7*(lim0-A0),7*(lim1+lim2-A1-A2),7*(lim3-A3),7*(b0+b1+b2),7*(b0+b1+b2+330-Math.max(A1,A2,V3[A3]))-30*b]
 }).filter(a=>a.every(z=>z>=-1e-8));
 if(!S.length){vecCache.set(key,null);return false;} const z=tested.map(m=>Math.max(...S.map(r=>r.reduce((s,a,j)=>s+((m>>j&1)?a:0),0))));vecCache.set(key,z);for(let k=0;k<tested.length;k++)sum[k]+=z[k];
 }
 const need=[...coeff.map(k=>k*dx),98*dy,98*dy];
 return tested.every((m,k)=>sum[k]>=7*need.reduce((s,a,j)=>s+((m>>j&1)?a:0),0));
}


const cache=new Map;function bill(x,y,R,m){let sum=0;for(let i=0;i<13;i++)for(let j=i+1;j<13;j++){
 const [u,s]=R[i],[v,t]=R[j],k=[x,y,u,s,v,t,m].join();
 let M=cache.get(k);
 if(M===undefined){M=Math.max(...choices(x,y,R[i],R[j]).map(([a,b])=>{
   let A0=6*x-5*(u+v)+4*a,A1=5*u-4*a,A2=5*v-4*a,A3=4*(a-(u===1&&v===1&&s===0&&t===0&&a===1?1:0));
   let r=[7*(462-V5[A0]-(7*y-6*(s+t)+5*b)),7*(462-Math.max(A0,V4[A1])-(6*s-5*b)),7*(462-Math.max(A0,V4[A2])-(6*t-5*b)),7*(330-Math.max(A1,A2,V3[A3]))-30*b];
   return r.reduce((z,a,s)=>z+(m>>s&1?a:0),0);
  }));cache.set(k,M);}
 sum+=M;
}
return sum;
}


function screen([x,y,U,V,R]){
 const dx=6*x-U,dy=V-7*y,pairs=[];
 const lo=15*x-5*dx, hi=lo+Math.floor(1.5*dx), lb=21*y+7*dy, hb=lb+Math.floor(1.5*dy);
 const asum=Array(13).fill(0),bsum=asum.slice();
 for(let i=0;i<13;i++)for(let j=i+1;j<13;j++){
   const Z=choices(x,y,R[i],R[j]);pairs.push([i,j,Z]);
 }
 const constraints=[];
 for(let a=-3;a<=3;a++)for(let b=-3;b<=3;b++)if(a||b)constraints.push([a,b]);
 for(const [a,b] of constraints){
  const req=a*(a<0?hi:lo)+b*(b<0?hb:lb);
  const cap=pairs.reduce((s,[i,j,Z])=>s+Math.max(...Z.map(([o,p])=>a*o+b*p)),0);
  if(cap<req)return 1;
 }
 for(let i=0;i<13;i++){
   const [u,v]=R[i];
   for(const [a,b] of constraints){
    const req=a*(a<0?5*u:5*u-dx)+b*(b<0?6*v+dy:6*v);
    const cap=pairs.reduce((s,[j,k,Z])=>s+(j===i||k===i?Math.max(...Z.map(([o,p])=>a*o+b*p)):0),0);
    if(cap<req)return 2;
   }
 }
 return 0;
}

let old=0,mid=0,final=0,ex=null;
for(const [x,y,P,L,h,m,N] of frontier(196).filter(([x,y])=>x<=185&&y<=185&&10*(2860-15*y)>=348*x-5*x*x&&10*(2860-15*x)>=348*y-5*y*y))for(const p of P){
const A=choices(x,y,p,p);if(!A.length)continue;
for(const q of P){if(q===p)continue;const U=12*p[0]+q[0],V=12*p[1]+q[1];if(U<L||U>h||V<m||V>N)continue;
const B=choices(x,y,p,q);if(!B.length)continue;
let ok=true;
for(const [u,v,g,j,k] of [[...p,A,B,11],[...q,B,B,12]]){
 const a=g.map(z=>z[0]), b=g.map(z=>z[1]),c=j.map(z=>z[0]),d=j.map(z=>z[1]);
 if(k*Math.min(...a)+(12-k)*Math.min(...c)>5*u||k*Math.max(...a)+(12-k)*Math.max(...c)<5*u-6*x+U||k*Math.min(...b)+(12-k)*Math.min(...d)>6*v+V-7*y||k*Math.max(...b)+(12-k)*Math.max(...d)<6*v){ok=false;break;}
}if(!ok)continue;
const R=Array(12).fill(p).concat([q]),S=R.map(([u,v])=>[y-v,x-u]);
if(![7,15].every(k=>bill(x,y,R,k)>=686*(V-7*y)&&bill(y,x,S,k)>=686*(6*x-U)))continue;old++;
if(!billF(x,y,U,V,R)||!billF(y,x,13*y-V,13*x-U,S))continue;mid++;
if(screen([x,y,U,V,R]))continue;
const req=15*x+21*y-5*(6*x-U)+7*(V-7*y)+Math.floor(1.5*(6*x-U))+Math.floor(1.5*(V-7*y));
if(66*Math.min(...A.map(([a,b])=>a+b))+12*Math.min(...B.map(([a,b])=>a+b))>req)continue;
final++;ex??=[x,y,p,q];
}}
if(JSON.stringify([old,mid,final,ex])!=='[195,31,1,[98,98,[40,58],[98,0]]]')throw Error(JSON.stringify({old,mid,final,ex}));
for(let w=2;w<=5;w++)if(990*w<(10+8*(5-w))*C(12,w-1))throw Error('LYM cost');
if(98*10+10*8<=990)throw Error('punctured LYM');
console.log('195 prior, 31 after inverse A, 1 after pair incidence, 0 after puncture');

```
