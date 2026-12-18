# Just above the sharp 0110 floor: a 6.93 plateau and a joint phase census

The [sharp affine height envelope](https://github.com/eliottcassidy2000/math/blob/197bf266c9cc67b0593546ea22abbd82b382c682/research/collatz-0110-sharp-height-dual-affine-envelope.md) and [two-sided ternary lanes](https://github.com/eliottcassidy2000/math/blob/028762fa9343f539acad3febb307e61751aca87a/research/hardy-collatz-fifth-split-ternary-lanes-height-floor.md) suggest the next test: what is actually left just **above** the height floor? Keep the same two named sites $m=25339+24576t$ and $p=45217+49152t$, with all odd sites below $6.93m$. The [prior descent replay](https://github.com/eliottcassidy2000/math/blob/9c2bd54bda65a6b748e81ac2877dbdd14e8dc2f0/research/hardy-collatz-144-1440-fifth-split-rank-fence.md) rules out $0\le t<2^{24}$; use that interval as the lower cutoff, not as a new computational claim.

## Exact plateau and joint test

1. **Forward.** Exact clipping at each affine comparison, to binary depth 38, leaves 1,540 classes modulo $2^{38}$. The same 1,540 classes, with the same unbounded parameter intervals, survive at the smaller cap $3^{15}/2^{21}$. By monotonicity the set is constant throughout this entire cap interval for this certificate. Every survivor is $t=3072\pmod{8192}$, splitting into 3072 and 11264 mod 16384.
2. **Backward.** The [paired inverse compiler](https://github.com/eliottcassidy2000/math/blob/86a9b63926a52bf7da25a50d1d40278428cbaf0a/research/collatz-144-1440-0110-paired-backward-sharp-height-collar.md) to 20 steps at each site, under cap 6.93, leaves 6,703 path-pair certificates, but only **4,219 distinct residues** modulo $8\cdot3^{19}$. Their digits mod 9 are precisely 3, 4, 6, 7. This is a necessary test: the last predecessor need not be tested for a further odd predecessor.
3. **Joint.** All residues in both banks are multiples of 8, so the CRT product is **6,497,260 unresolved classes modulo 319,479,999,370,622,926,848**, a fraction below $2.034\times10^{-14}$. The first parameter surviving both finite tests is **28,198,854,740,992**; if imposing the separate assumed input $m\ge2^{64}$, the first is **834,610,490,199,040**. Those are first representatives of unresolved finite classes, not proposed cycles.

The [1440 tournament read](https://github.com/eliottcassidy2000/numerology/blob/53fb6d8a2e4d80634a147273f5b1d5f9d688c51/1440/tournament-vandermonde-and-collatz-third-ternary-read.md) adds a factor of 5, but in this joint certificate all binary projections mod 16 and mod 32 are already zero; mod 9 sees the four allowed lanes and mod 5 sees all five. Thus the ambient read does not tell apart the two mod-16384 survivors or the deeper predecessor addresses. The mod-5 square-mark checks elsewhere constrain a different marked event.

## Replay and scope

Both compilers clip integer parameter intervals, not sampled heights. Forward rejection at the upper cap requires a known **odd** site. Backward exponent 5 or higher would already take a target $\ge m$ above the cap, so exponents 1 through 4 suffice. The least joint representative is found by checking the explicit CRT combination for each pair, not by scanning the full period. This is an all-address finite-certificate statement; it does not rule out cycles with larger spread or convert the surviving phases into integer cycles.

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
let A=[[0n,8n,0n,null,m0,8n*m1,p0,8n*p1]];
const stats=[];
function pass(A,k){
 let B=[];
 for(const [t,D,L,U,y,a,z,b] of A){
  for(let r=0n,delta=(a%3n?3n:1n);r<delta;r++){
   let t1=t+D*r,D1=D*delta, yy=y+a*r,aa=a*delta,zz=z+b*r,bb=b*delta,lo=cl(L-r,delta),hi=U===null?null:fl(U-r,delta);
   if(hi!==null&&lo>hi||mod(yy)===0)continue;
   let M0=m0+m1*t1,M1=m1*D1;
   for(let e=1;e<=4;e++){
    const q=1n<<BigInt(e),u0=q*yy-1n,u1=q*aa;if(u0%3n)continue;
    const x=u0/3n,ax=u1/3n;
    let Q=clip(lo,hi,x-M0,ax-M1);
    if(Q)Q=clip(...Q,cap*M0-1n-bot*x,cap*M1-bot*ax);
    if(Q)B.push([t1,D1,...Q,zz,bb,x,ax]);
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

const F=exact(38,693n,100n),J=exact(38,14348907n,2097152n);
const R=calc(20,693,100),P2=1n<<38n,P3=3n**19n,period=P2*P3;
const ff=F.leaves.map(x=>BigInt(x[0])), rr=[...new Set(R.A.map(x=>String(x[0]/8n)))].map(BigInt);
const phase=values=>[...new Set(values)].sort().join();
if(F.exceed||J.exceed||ff.length!==1540||J.leaves.length!==1540||
   F.leaves.some(x=>x[2]!=="0"||x[3]!==null)||J.leaves.some(x=>x[2]!=="0"||x[3]!==null)||
   phase(F.leaves.map(x=>x[0]))!==phase(J.leaves.map(x=>x[0]))||
   phase(ff.map(x=>String(x%16384n)))!=="11264,3072")throw Error("forward");
if(R.A.length!==6703||rr.length!==4219||R.A.some(z=>z[1]!==8n*P3||z[2]!==0n||z[3]!==null)||
   phase(rr.map(x=>String(8n*x%9n)))!=="3,4,6,7")throw Error("reverse");
function inv(a,b){let c=1n,d=0n,m=b;while(b){const q=a/b;[a,b]=[b,a-q*b];[c,d]=[d,c-q*d];}return(c%m+m)%m;}
const D=P2/8n,I=inv(D,P3),q=rr.map(x=>x*I%P3);
const T=((1n<<64n)-25339n+24575n)/24576n;
let min=period, secure=period+T;
for(const y of ff){
 const x=y/8n,w=x*I%P3;
 for(const u of q){
  let k=u-w;if(k<0n)k+=P3;const z=8n*(x+D*k);
  if(z<min)min=z;const s=z>=T?z:z+period;if(s<secure)secure=s;
 }
}
if(min!==28198854740992n||secure!==834610490199040n||
   BigInt(ff.length)*BigInt(rr.length)!==6497260n||period!==319479999370622926848n)throw Error([min,secure]);

```
