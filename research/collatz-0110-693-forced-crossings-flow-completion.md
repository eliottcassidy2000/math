# The 6.93 0110 collar forces 38 band changes, and 44 at minimum top occupancy

Use the [joint phase census](https://github.com/eliottcassidy2000/math/blob/1fd4ef95e2c82ed3696070e8f29b7f95780b1273/research/collatz-0110-critical-height-plateau-joint-binary-ternary-census.md) and the [named-site occupancy calculation](https://github.com/eliottcassidy2000/math/blob/e3ce8951bf38ac565f20dd762cf142b272b65280/research/collatz-0110-693-odd-height-occupancy-frontier.md) on the least-gap 0110 chart. Exact counting of the **arrows** along the two forward and two backward probes forces any such hypothetical cycle with odd maximum below $6.93m$ to have at least **38 distinct band-changing odd edges**. They account for at least **102 ordinary moves** (count an odd step and each subsequent halving separately). If the finite histories name only eight sites at or above $4m$, the two lower bounds become **44 edges and 119 moves**, in addition to the earlier 46-site lower bound at $2m$.

## Close the signed flow, not just the count

On the three bands, count observed upward crossings of the cuts $2m,4m$ as $u_1,u_2$, downward as $v_1,v_2$, and let $z$ count observed arrows descending across both cuts. The number of observed changing arrows is $u_1+u_2+v_1+v_2-z$. Use the prior slope-separation proof: backward source sites are disjoint from forward source sites and from each other, and forward equal affine sources are counted only once. A forward arrow counts only when the next odd site is actually determined.

A cycle must balance the two cuts separately. Put $b_i=u_i-v_i$, $P_i=\max(b_i,0)$ and $Q_i=\max(-b_i,0)$. No upward arrow can skip a band, but a downward arrow can cross both. The least number of additional arrows in the relaxed three-band flow is
```
max(P1,P2) + Q1 + Q2.
```
Indeed each deficit $Q_i$ needs an upward arrow across that cut, and the positive downward demands use one shared double-drop whenever both are positive. Choosing those arrows balances both cuts, so the flow calculation itself is sharp. It makes no claim that the extra arrows can be realized by actual integers.

For ordinary move cost, a rise takes at least 2 moves, an adjacent drop at least 3, and a double drop at least 4. Thus the minimum further move charge in the same relaxation is $3(P_1+P_2)-2\min(P_1,P_2)+2(Q_1+Q_2)$. The observed words contribute their own exact counts, not these prices. This distinguishes cost on a changing edge from population in its destination band.

## Exact frontiers of the finite tests

For each cut the cycle also needs at least $\max(u_i,v_i)$ arrows **in each direction**. The exact lower frontier of these two per-direction bounds across the retained profiles is
```
(10,10), (11,9), (12,8), (14,6), (18,5).
```
In particular the individually smallest demands, 10 at $2m$ and 5 at $4m$, cannot be combined. Using the CRT independence of the two finite address banks, combine the exact occupancy and arrow profiles and apply the balance formulas. The numerical optima concern the *finite certificates and relaxed closing flow*, not an attainable Collatz cycle. The profiles preserve the extra directed information that the earlier 144/1440 residue projections and occupancy-only test forget.

## Exact replay

The two phase compilers below are from the joint census, with an arrow-profile register added to the inverse compiler. In the forward compiler the observed traces are reconstructed from the retained leaves, preserving the seed names. Last backward sites are required to be units mod 3, using one additional local ternary split.

```js
function exact(D,A,C,T=1n<<24n, budget=2500000){
const counts=Array(D+1).fill(0), min=Array(D+1).fill(null);
const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b), ceil=(a,b)=>-floor(-a,b);
function cut(lo,hi,a,b){
 if(!b)return a>=0n?[lo,hi]:null;
 if(b>0n){const q=ceil(-a,b);if(q>lo)lo=q;}
 else {const q=floor(a,-b);if(hi===null||q<hi)hi=q;}
 return hi!==null&&lo>hi?null:[lo,hi];
}
function go(x,a,m,b,L,U){
 while(true){
   const p=cut(L,U,x-m,a-b);if(!p)return null;[L,U]=p;
   if(a&1n)return [x,a,L,U];
   if(x&1n){
    const h=cut(L,U,A*m-C*x-1n,A*b-C*a);if(!h)return null;[L,U]=h;
    x=(3n*x+1n)/2n;a=3n*a/2n;
   }else{x/=2n;a/=2n;}
 }
}
let work=0,exceed=false,leaves=[];
function rec(d,t,q,m,b,x,a,y,c,L,U){
 if(exceed||++work>budget){exceed=true;return;}
 const f=go(x,a,m,b,L,U);if(!f)return;
 const g=go(y,c,m,b,f[2],f[3]);if(!g)return;
 [L,U]=[g[2],g[3]];counts[d]++;const l=t+q*L;if(min[d]===null||l<min[d])min[d]=l;
 if(d===D){leaves.push([t,q,L,U,m,b].map(x=>x===null?null:String(x)));return;}
 for(let e=0n;e<2n;e++){
  const low=ceil(L-e,2n),high=U===null?null:floor(U-e,2n);if(high!==null&&low>high)continue;
  rec(d+1,t+q*e,2n*q,m+b*e,2n*b,f[0]+e*f[1],2n*f[1],g[0]+e*g[1],2n*g[1],low,high);
 }
}
rec(0,0n,1n,25339n,24576n,25339n,24576n,45217n,49152n,T,null);
return {leaves,counts,min:min.map(x=>x===null?null:String(x)),work,exceed};
}
function calc(K,C=4,Bot=1){
const m0=25339n,m1=24576n, p0=45217n,p1=49152n, cap=BigInt(C),bot=BigInt(Bot);
const fl=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y), cl=(x,y)=>-fl(-x,y);
const mod=(x)=>Number((x%3n+3n)%3n);
function clip(L,U,a,b){ // L<=s<=U and a+b*s>=0
 if(b===0n)return a>=0n?[L,U]:null;
 if(b>0n){const t=cl(-a,b);if(t>L)L=t;}
 else{const t=fl(a,-b);if(U===null||t<U)U=t;}
 return U!==null&&L>U?null:[L,U];
}
let A=[[0n,8n,0n,null,m0,8n*m1,p0,8n*p1,[0,0,0,0,0,0,0,0]]];
const stats=[];
function pass(A,k){
 let B=[];
 for(const [t,D,L,U,y,a,z,b,G] of A){
  for(let r=0n,delta=(a%3n?3n:1n);r<delta;r++){
   let t1=t+D*r,D1=D*delta, yy=y+a*r,aa=a*delta,zz=z+b*r,bb=b*delta,lo=cl(L-r,delta),hi=U===null?null:fl(U-r,delta);
   if(hi!==null&&lo>hi||mod(yy)===0)continue;
   let M0=m0+m1*t1,M1=m1*D1;
   for(let e=1;e<=4;e++){
    const q=1n<<BigInt(e),u0=q*yy-1n,u1=q*aa;if(u0%3n)continue;
    const x=u0/3n,ax=u1/3n;
    let Q=clip(lo,hi,x-M0,ax-M1);
    if(Q)Q=clip(...Q,cap*M0-1n-bot*x,cap*M1-bot*ax);
    if(Q){let z=G.slice(),i=band(x,ax,M0,M1),j=band(yy,aa,M0,M1);mark(z,i,j,e);z[6]+=i>=1;z[7]+=i===2;B.push([t1,D1,...Q,zz,bb,x,ax,z]);}
   }
  }
 }
 return B;
}
for(let j=1;j<=2*K;j++){
 A=pass(A,j);
 if(j%2===0){
  let den=A.reduce((best,x)=>x[1]>best?x[1]:best,8n);
  let count=A.reduce((s,x)=>s+(x[3]===null?den/x[1]:0n),0n);
  stats.push([j/2,A.length,String(den),String(count),A.filter(x=>x[3]!==null).length]);
 }
 if(A.length>2e5||!A.length)break;
}
return {A,stats};}
function band(x,s,m,b){return s>4n*b||s===4n*b&&x>=4n*m?2:s>2n*b||s===2n*b&&x>=2n*m?1:0;}
function mark(G,i,j,e){if(i===j)return;if(i<j){if(j-i!==1)throw Error("rise");G[i]++;}else{for(let k=j;k<i;k++)G[2+k]++;if(i-j===2)G[4]++;}G[5]+=1+e;}
function cross(exact,calc){
 const F=exact(38,693n,100n).leaves,R=calc(20,693,100).A, M=24576n*(1n<<38n);
 const U=new Set(),V=new Set();
 for(const [tt] of F){const t=BigInt(tt),m=25339n+24576n*t,S=new Set(),G=[0,0,0,0,0,0,0,0],H=new Set();
  for(let [x,a] of [[m,M],[45217n+49152n*t,2n*M]]){
   let p=null,prev=-1,e=0;
   while(!(a&1n)){
    if(x&1n){const k=band(x,a,m,M);if(!H.has([x,a].join())){H.add([x,a].join());G[6]+=k>=1;G[7]+=k===2;}if(p!==null&&!S.has(p)){S.add(p);mark(G,prev,k,e);}p=[x,a].join();prev=k;e=1;x=(3n*x+1n)/2n;a=3n*a/2n;}
    else{e++;x/=2n;a/=2n;}
   }
  }
  U.add(G.join());
 }
 for(const [t,D,L,U0,y,a,z,b,G] of R)if([0n,1n,2n].some(j=>(y+a*j)%3n&&(z+b*j)%3n))V.add(G.join());
 const minima=Array(7).fill(Infinity),fp=new Map(),ref=[],lowcuts=new Map(),lowhi=new Map();
 for(const x of U)for(const y of V){
  const [u,v,w,z,c,f,N,H]=x.split(",").map((u,j)=>+u+ +y.split(",")[j]);
  const b=u-w,d=v-z,B=Math.max(0,b),D=Math.max(0,d),p=Math.max(0,-b),q=Math.max(0,-d);
  const obs=u+v+w+z-c,need=Math.max(B,D)+p+q,total=obs+need,
      moves=f+3*(B+D)-2*Math.min(B,D)+2*(p+q);
  const list=[obs,total,moves,Math.max(u,w),Math.max(v,z),need,f];
  for(let j=0;j<list.length;j++)minima[j]=Math.min(minima[j],list[j]);
  fp.set(total,Math.min(fp.get(total)??Infinity,moves));const cc=[Math.max(u,w),Math.max(v,z)];lowcuts.set(cc[0],Math.min(lowcuts.get(cc[0])??Infinity,cc[1]));const v0=lowhi.get(H)??[Infinity,Infinity,Infinity];lowhi.set(H,[Math.min(v0[0],total),Math.min(v0[1],moves),Math.min(v0[2],N)]);
  if(total<=48)ref.push([u,v,w,z,c,f,total,moves]);
 }
 let wall=Infinity,front=[];for(const [a,b] of [...fp].sort((x,y)=>x[0]-y[0]))if(b<wall){wall=b;front.push([a,b]);}
 let frontier=[],s=Infinity;for(const [x,y] of [...lowcuts].sort((a,b)=>a[0]-b[0]))if(y<s){frontier.push([x,y]);s=y;}return [U.size,V.size,minima,front,frontier,[...lowhi].sort((a,b)=>a[0]-b[0]).slice(0,12)];
}
const a=cross(exact,calc);
if(String(a[2])!=="38,38,102,10,5,0,100"||String(a[4])!=="10,10,11,9,12,8,14,6,18,5"||
   String(a[5][0])!=="8,44,119,46")throw Error(a);
```
