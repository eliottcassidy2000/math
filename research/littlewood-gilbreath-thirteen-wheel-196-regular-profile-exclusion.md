# No 196-row thirteen-wheel crown has constant named degrees

In the two-directed-difference crown model, call a family **regular on both shores** if the number of low rows at a coordinate is constant across the 13 coordinates, and likewise for high rows. The constants can differ. No 196-row family has this property. The previous [166–196 unrestricted bracket](https://github.com/eliottcassidy2000/math/blob/23701cc2fe947ab11f8b168e3f2cea5a05d07edb/research/gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md) is unchanged: any 196-row witness now has to break named-coordinate symmetry.

The useful extension is a **low-shadow surplus ledger**, applicable even without regularity. Instead of spending all available space on the high shadow, invert the upper-shadow inequalities to see how much room the low shadow actually has.

## 1. Price both sides of a named pair in the same read

Use the [two-coordinate definitions](https://github.com/eliottcassidy2000/math/blob/e4b3805525927ef04a32564db7436d5310f91188/research/gilbreath-thirteen-wheel-capacity-197-two-coordinate-shadow.md): A0,A1,A2,A3 count the low-side shadows in named slices 00,10,01,11, lifted on the eleven unnamed coordinates to ranks 5,4,4,3 respectively. B0–B3 are the corresponding high-side slices at ranks one higher. A tilde denotes the actual count. Write b_s for a valid B lower bound, rounded up in slice 11. Let I_j(z)=max{m:V_j(m)≤z}, the inverse of the Kruskal–Katona upper-shadow lower bound on eleven coordinates. Then actual A counts are bounded above by
```
A00 cap = min(I5(462−b0), 462−b1, 462−b2)
A10 cap = min(I4(462−b1), 330−b3)
A01 cap = min(I4(462−b2), 330−b3)
A11 cap = I3(330−b3)
```
The cross constraints follow by adding the missing named element to an A set. The same-slice constraint follows by adding an unnamed element. No overlap between two contributions has been assumed away.

Subtract the baseline A counts from the caps to obtain available surplus in each slice. If x low rows have total weight U, the sums of the actual extra A counts, over the 78 pairs, must be at least **44(6x−U)** for 00, **140(6x−U)** for 10+01, and **50(6x−U)** for 11. For a row of weight w, compute the per-unit surplus by summing its maximal-chain contributions on pairs it misses, meets once, or meets twice, then dividing by 6−w. This gives:
```
  w   00   10+01   11
  5   44    140    50
  4  126    264    78
  3  362    608   161
```
A weight-2 row would force every other row to omit both its coordinates. On the remaining eleven coordinates, split at weight five and complement the high half. In each half the immediate lower shadows are disjoint antichains, and every row contributes at least 5/C(11,4)=1/66 to their chain sum. Thus a 196-row family has no weight-2 row, nor weight-11 row by complement. The table covers every nonbaseline low weight.

Test the three A-side bills alongside the B-side first-three-slices bill from the 196 proof. For any nonnegative combination, the same pair overlaps must pay every term, so maximize the combined slack at each pair, not its summands separately. Complement and repeat. Independent maximization across different pairs relaxes the test and remains safe.

## 2. Regular 196 frontier

The older coordinate ledger and heavy-shadow tests leave **15** constant named degree profiles. The new low-side bill leaves only:
```
low rows   high rows   low degree   high degree
  94         102           43          55
  96         100           44          54
  98          98           45          53
```
For all three, every admissible named pair has overlap sum a+b≥46, so the total required count of incidences on pairs is at least 3,588. Yet the same count by rows is bounded by 3,542, 3,543, 3,542, respectively. Indeed, put d=6−w on a low row and d=w−7 on a high row. Their pair counts are 15−5d+C(d,2) and 21+7d+C(d,2). Since 0≤d≤4, C(d,2)≤3d/2 (the exclusion of extreme weights is not needed in this last inequality). Summing yields the claimed upper bounds. Thus all three are impossible.

This does not lower the unrestricted crown ceiling or imply anything about realizable prime gaps. It isolates a new obstruction in a part of the 196 frontier and keeps the two kinds of slack explicit for irregular profiles.

## Exact JavaScript replay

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



function inv(V,t){let l=-1,h=V.length;while(h-l>1){let m=(l+h)>>1;if(V[m]<=t)l=m;else h=m;}return l;}
function lowBill(x,y,u,v,Z){
 const mask=[1,2,3,4,5,6,7,9,10,11,12,13,14,15], mx=Array(mask.length).fill(-Infinity);
 for(const [a,b] of Z){
  const A=[6*x-10*u+4*a,2*(5*u-4*a),4*a], r0=7*y-12*v+5*b,r1=6*v-5*b,r3=Math.ceil(30*b/7);
  const t0=Math.min(inv(V5,462-r0),462-r1),t1=Math.min(inv(V4,462-r1),330-r3),t2=inv(V3,330-r3);
  const z=[7*(t0-A[0]),7*(2*t1-A[1]),7*(t2-A[2]),7*(1386-V5[A[0]]-2*Math.max(A[0],V4[A[1]/2])-r0-2*r1)];
  if(z.some(x=>x<0))continue;
  mask.forEach((m,i)=>{mx[i]=Math.max(mx[i],z.reduce((s,x,j)=>s+((m>>j&1)?x:0),0));});
 }
 const dx=6*x-13*u,dy=13*v-7*y, need=[308*dx,980*dx,350*dx,686*dy];
 return mask.every((m,i)=>78*mx[i]>=need.reduce((s,x,j)=>s+((m>>j&1)?x:0),0));
}
let prev=0,remain=[];
for(const [x,y,P,L,h,m,N] of frontier(196).filter(([x,y])=>x<=185&&y<=185&&10*(2860-15*y)>=348*x-5*x*x&&10*(2860-15*x)>=348*y-5*y*y))for(const [u,v] of P){
 const U=13*u,V=13*v,R=Array.from({length:13},()=>[u,v]),S=Array.from({length:13},()=>[y-v,x-u]);if(U<L||U>h||V<m||V>N)continue;
 const Z=choices(x,y,[u,v],[u,v]);if(!Z.length)continue;
 const A=Z.map(z=>z[0]),B=Z.map(z=>z[1]);if(12*Math.min(...A)>5*u||12*Math.max(...A)<5*u-(6*x-U)||12*Math.min(...B)>6*v+V-7*y||12*Math.max(...B)<6*v)continue;
 if(![7,15].every(k=>bill(x,y,R,k)>=686*(V-7*y)&&bill(y,x,S,k)>=686*(6*x-U)))continue;prev++;
 if(lowBill(x,y,u,v,Z)&&lowBill(y,x,y-v,x-u,Z.map(([a,b])=>[y-2*v+b,x-2*u+a])))
   remain.push([x,y,u,v,78*Math.min(...Z.map(([a,b])=>a+b)),15*x+21*y-5*(6*x-U)+7*(V-7*y)+Math.floor(1.5*(6*x-U))+Math.floor(1.5*(V-7*y))]);
}
if(prev!==15||JSON.stringify(remain)!=='[[94,102,43,55,3588,3542],[96,100,44,54,3588,3543],[98,98,45,53,3588,3542]]')throw Error(JSON.stringify({prev,remain}));
console.log('15 prior regular profiles; 12 low-shadow exclusions; 3 pair-inventory exclusions');

```
