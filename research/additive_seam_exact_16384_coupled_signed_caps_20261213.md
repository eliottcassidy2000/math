# Exact unrestricted 16,384-row additive seam: 16,769,024

Combine [Shannon's signed polar clique recurrence](https://github.com/eliottcassidy2000/math/blob/3302158a54a2620486183bda81fb96e3a3d85236/research/shannon_additive_seam_exact_8192_signed_polar_clique_counts_20261213.md) with [Galois's coupled rectangle budget](https://github.com/eliottcassidy2000/math/blob/678bdc0a91904353a713e77ba0b452b87edd8f41/research/additive_seam_8192_coupled_transverse_degree_floor_20261213.md). The key is to improve the **nonoptimal** 8192-row floor, not the already sharp minimum there.

At q=8192, suppose no optimal half and M≤4190936. Shannon gives H=1046890 on all halves. The cap model and m≤M−4H leave only m≤387 or 2896≤m≤3376. A high direction exists by averaging and high directions plus zero form a subspace since 2·2896−3376>387. Summing both bands leaves only subspace sizes 512 and 1024. Let b=u−1,N=q(q/u−1),z the high mean, and p(t)=t(q−2t)(1−u/q)/2. The rectangle proof requires X−S_N(X)/b≥mean p(m_d), where X=M−bz and S_N is the balanced transverse degree-pair cost. Concavity bounds the mean below by the chord joining the endpoints at 2896 and 3376. The function X−S_N(X)/b is increasing over the full feasible range; the resulting necessary test after substituting X≤4190936−bz is maximized at z=3376, because the chord slope is less than −b. The replay checks both endpoint margins are strictly negative. The no-optimal-half branch therefore costs at least **4190938**. The branch with an optimal half has next cost at least 4190208+3072, so 4190938 is an unconditional nonoptimal floor.

At q=16384 insert H=4190938 into the signed-cap half recurrence. A candidate without an optimal affine half costs at least **16769506**, strictly above the three-bit pullback **16769024**. The optimal-half bound and equality classification then give the exact minimum and force eight parallel affine eleven-flats in every minimizing mask. The first nonminimum is at least 16769506, not claimed attained. At q=32768 this gives the new bracket **67089456–67092480** by the signed cap recursion alone.

```js
const CC=Array.from({length:40},()=>Array(40).fill(0));for(let n=0;n<40;n++){CC[n][0]=1;for(let a=1;a<=n;a++)CC[n][a]=(CC[n-1]?.[a]||0)+CC[n-1][a-1];}const C=(n,a)=>CC[n][a];const S=k=>{let z=0;for(let i=0;i<=k;i++)z+=C(k,i)*([1,1,-1,-1][i%4]);return z;};
const D=(n,r)=>{let a=Math.floor(n/r),b=n%r;return (r-b)*a*(a-1)/2+b*a*(a+1)/2;};
function model(r) {
 const q=2**r, max=r+(r%2), bad=2*r+1+(r%2), base=4;
 const cap=Object.fromEntries(Array.from({length:max-base},(_,i)=>{const j=i+base+1;return [j,Math.floor(Math.min(2**(r-(j-1-(j%2===0?1:0))-1),2*j-1>2*r?0:2**(2*r-2*j-1)-2**(r-2*j-1)*S(2*j-1)))];}));
 const T=Array.from({length:max+1},()=>[]);for(let n=0;n<=q/2;n++){
  T[base][n]=D(n,base);
  for(let w=base+1;w<=max;w++){
   if(n<w){T[w][n]=T[w-1][n];continue}
   const k=n-w;
   let X=k;for(let a=base+1;a<=w;a++){let budget=C(w,a)*(cap[a]-w+a);let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}
   T[w][n]=Math.min(T[w-1][n],Math.max(D(n,w),X+T[w][k]));
  }
 }
 const K=Array.from({length:bad+1},()=>[]),jb=4;
const caps=Array.from({length:bad+1},(_,a)=>a>2*r||a<1?0:Math.floor(2**(2*r-a-2)-2**(r-a-1)*S(a-1)));const jc=a=>caps[a];
for(let n=0;n<=q/2;n++){K[jb][n]=D(n,jb);for(let w=jb+1;w<=bad;w++){let v=K[w-1][n];if(n<w){K[w][n]=v;continue;}let k=n-w,X=k;for(let a=jb+1;a<=w;a++){let budget=C(w,a)*(jc(a)-w+a);if(budget<0){X=Infinity;break;}let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}K[w][n]=Math.min(v,Math.max(D(n,w),X+K[w][k]));}}
return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+K[bad][m]),cap};
}


function floor(r,H){
 let q=2**r,f=model(r).f,best=Infinity;
 for(let m=Math.ceil(2*H/(q/2-1));m<=q/2;m++)
   best=Math.min(best,Math.max(4*H+m,f(m),q/2+2+Math.ceil(8*(q/2-1)*H/q)-2*m));
 return best;
}


const q=8192,H=1046890,B=4190936,s=387,l=2896,h=B-4*H;
const f=model(13).f;
for(let m=s+1;m<l;m++) if(f(m)<=B)throw Error("middle band "+m);
if(2*l-h<=s||4*H/(q-1)<=s)throw Error("band consistency");
const sizes=[];
for(let u=2;u<=q;u*=2){
 const b=u-1;
 if(s*(q-u)+h*b>=4*H+l&&l*b<=B)sizes.push(u);
}
if(sizes.join()!=="512,1024")throw Error(sizes);
for(const u of sizes){
 const b=u-1,N=q*(q/u-1),x=B-b*h,k=Math.floor(2*x/N);
 const p4=m=>2*m*(q-2*m)*(q-u)/q;
 const S=k*(2*x-N*(k+1)/2);
 if(2*Math.floor(2*(B-b*l)/N)>=b||p4(h)-p4(l)>=-4*b*(h-l)||4*b*x-4*S-b*p4(h)>=0)throw Error("rectangle "+u);
}
if(floor(14,4190938)!==16769506||floor(15,16769506)!==67089456)throw Error("floor");
```
