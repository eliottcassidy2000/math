"use strict";
// Shannon's signed model, followed by the coupled rectangle scan at two ranks.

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


const solve=(F,q,H,B,Mmin)=>{
 const occ=[];for(let m=0;m<=q/2;m++)if(F[m]<=B){if(!occ.length||m>occ.at(-1)[1]+1)occ.push([m,m]);else occ.at(-1)[1]=m;}
 if(occ.length!==2||occ[0][0]!==0||2*occ[1][0]-q/2<=occ[0][1])throw Error(JSON.stringify(occ));
 const l=occ[1][0],lo=occ[0][1],kept=[];if(lo*(q-1)>=Mmin)throw Error('could be all low');for(let M=Mmin;M<=B;M+=2){
  const h=Math.min(q/2,M-4*H,occ[1][1]);if(h<l){if(lo*(q-1)>=M)throw Error("could be all low");continue;}
  for(let u=2;u<=q;u*=2){const b=u-1;if(h*b+lo*(q-1-b)<M||l*b>M)continue;
   const N=q*(q/u-1),p=m=>2*m*(q-2*m)*(q-u)/(4*q),slope=(1-u/q)*(q/2-h-l);
   const z=Math.min(h,M/b);if(-b-slope<0){kept.push([M,u,"cannot use monotonicity"]);continue;}
   const X=z===h? M-h*b : 0,D=2*X,k=Math.floor(D/N),S=k*(D-N*(k+1)/2),P=z===h?p(h):p(l)+(z-l)*slope;
   if(b*(X-P)>=S)kept.push([M,u,h]);
  }
 }return{first:kept[0],u:[...new Set(kept.map(x=>x[1]))],last:kept.at(-1),occ,count:kept.length};
};
const expected1=4190938, expected2=16770508;
function tryRank(r,H,B,L) {
 const q=2**r,F=model(r).f,weights=Array.from({length:q/2+1},(_,m)=>F(m));
 if(weights.some(x=>!Number.isSafeInteger(x)))throw Error("noninteger bound");
 return solve(weights,q,H,B,L);
}
const a=tryRank(13,1046890,4193280,4190456);
if(a.first[0]!==expected1)throw Error(JSON.stringify(a));
const b=tryRank(14,expected1,16771000,16767578);
if(b.first[0]!==expected2)throw Error(JSON.stringify(b));
console.log({a,b,exact14:16384*(2048-1)/2,nonminimumFloor:expected2});

const c=tryRank(15,16770508,67095800,67093464);
if(c.first[0]!==67095548)throw Error(JSON.stringify(c));
const d=tryRank(16,67095548,268412000,268404944);
if(d.first[0]!==268409224)throw Error(JSON.stringify(d));
if(floor(15,16770508)!==67093464||floor(16,67095548)!==268404943)throw Error("floor check");
console.log({c,d,exact15:67092480,exact16:268402688});
