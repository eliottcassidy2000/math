# Exact unrestricted 32,768-row seam: 67,092,480

Reuse the [signed clique and coupled transverse-degree composition](https://github.com/eliottcassidy2000/math/blob/fb0f3d3381d7a53353a495d6ed593d9422a1a752/research/additive_seam_exact_16384_coupled_signed_caps_20261213.md) at 16,384 rows, this time above the optimum. At a total M≤16770400, if no optimal 8192-half occurs then the half floor H=4190938 gives the direction ceiling 6648. The signed caps leave only direction counts ≤774 or ≥5753. There is a high direction by averaging, and the direction inequality closes the high set under addition. The only possible high subspace sizes are 1024 and 2048.

Use the same coupled endpoint bound: X−S_N(X)/b must be at least the chord lower bound for the average of p(m_d), where p(t)=t(q−2t)(1−u/q)/2. On substituting the ceiling on X, its margin is maximized at high mean 6648; the replay certifies this by the two slope inequalities. At that endpoint the margins are below −434412 and −5903135 respectively. So the no-optimal-half branch is impossible through 16770400. A nonminimizer with an optimal half costs at least 16769024+6144, so **16770402** is an unconditional floor on nonminimizers at 16,384.

The next signed recurrence with H=16770402 then excludes the branch with no optimal half up to **67093038** at 32,768. The matched join proves exact minimum **67092480**, achieved by the three-bit pullback and rigid as eight parallel affine twelve-flats. The first nonminimum is at least **67093040**. Substituting that second-cost floor at 65,536 gives bracket **268394912–268402688**.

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


const q=16384,H=4190938,B=16770400,s=774,l=5753,h=B-4*H;
const f=model(14).f;
for(let m=s+1;m<l;m++) if(f(m)<=B)throw Error("middle band");
if(2*l-h<=s||4*H/(q-1)<=s)throw Error("band consistency");
const sizes=[];
for(let u=2;u<=q;u*=2){
 const b=u-1;if(s*(q-u)+h*b>=4*H+l&&l*b<=B)sizes.push(u);
}
if(sizes.join()!=="1024,2048")throw Error(sizes);
for(let u of sizes){
 const b=u-1,N=q*(q/u-1),x=B-b*h,k=Math.floor(2*x/N);
 const p4=m=>2*m*(q-2*m)*(q-u)/q;
 const S=k*(2*x-N*(k+1)/2);
 if(2*Math.floor(2*(B-b*l)/N)>=b||p4(h)-p4(l)>=-4*b*(h-l)||4*b*x-4*S-b*p4(h)>=0)throw Error("rectangle");
}
if(floor(15,16770402)!==67093040||floor(16,67093040)!==268394911)throw Error("floor");
```
