
const CC=Array.from({length:40},()=>Array(40).fill(0));for(let n=0;n<40;n++){CC[n][0]=1;for(let a=1;a<=n;a++)CC[n][a]=(CC[n-1]?.[a]||0)+CC[n-1][a-1];}const C=(n,a)=>CC[n][a];
function floorDiv(n,d){
 if(!Number.isSafeInteger(n)||!Number.isSafeInteger(d)||d<1)throw Error("noninteger recurrence argument");
 let k=Math.floor(n/d);
 if(!Number.isSafeInteger(k*d)||!Number.isSafeInteger((k+1)*d))throw Error("range");
 if(k*d>n)k--;
 if((k+1)*d<=n)k++;
 return k;
}
const S=k=>{let z=0;for(let i=0;i<=k;i++)z+=C(k,i)*([1,1,-1,-1][i%4]);return z;};
const D=(n,r)=>{let a=Math.floor(n/r),b=n%r;return (r-b)*a*(a-1)/2+b*a*(a+1)/2;};
function model(r) {
 const q=2**r, max=r+(r%2), bad=2*r+1+(r%2), base=4;
 const cap=Object.fromEntries(Array.from({length:max-base},(_,i)=>{const j=i+base+1;return [j,Math.floor(Math.min(2**(r-(j-1-(j%2===0?1:0))-1),2*j-1>2*r?0:2**(2*r-2*j-1)-2**(r-2*j-1)*S(2*j-1)))];}));
 const T=Array.from({length:max+1},()=>[]);for(let n=0;n<=q/2;n++){
  T[base][n]=D(n,base);
  for(let w=base+1;w<=max;w++){
   if(n<w){T[w][n]=T[w-1][n];continue}
   const k=n-w;
   let X=k;for(let a=base+1;a<=w;a++){let budget=C(w,a)*(cap[a]-w+a);let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-floorDiv(budget-k*C(b,a),C(b,a-1)));}
   T[w][n]=Math.min(T[w-1][n],Math.max(D(n,w),X+T[w][k]));
  }
 }
 const K=Array.from({length:bad+1},()=>[]),jb=4;
const caps=Array.from({length:bad+1},(_,a)=>a>2*r||a<1?0:Math.floor(2**(2*r-a-2)-2**(r-a-1)*S(a-1)));const jc=a=>caps[a];
for(let n=0;n<=q/2;n++){K[jb][n]=D(n,jb);for(let w=jb+1;w<=bad;w++){let v=K[w-1][n];if(n<w){K[w][n]=v;continue;}let k=n-w,X=k;for(let a=jb+1;a<=w;a++){let budget=C(w,a)*(jc(a)-w+a);if(budget<0){X=Infinity;break;}let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-floorDiv(budget-k*C(b,a),C(b,a-1)));}K[w][n]=Math.min(v,Math.max(D(n,w),X+K[w][k]));}}
return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+K[bad][m]),cap};
}


function floor(r,H){
 let q=2**r,f=model(r).f,best=Infinity;
 for(let m=Math.ceil(2*H/(q/2-1));m<=q/2;m++)
   best=Math.min(best,Math.max(4*H+m,f(m),q/2+2+Math.ceil(8*(q/2-1)*H/q)-2*m));
 return best;
}


const q17=131072, M17=q17*(q17/8-1)/2;
const noOpt17=floor(17,268423168);
if(noOpt17!==1073737996||noOpt17<=M17+3*q17/8)throw Error("rank-17 floor");
let H=BigInt(M17+3*q17/8);
const result=[];
for(let r=18;r<=20;r++){
 const q=1n<<BigInt(r),M=q*(q/8n-1n)/2n,D=q-2n;
 const noOpt=2n*((2n*H*(q-1n)+D-1n)/D);
 const next=M+3n*q/8n;
 result.push([r,String(M),String(noOpt)]);
 if(noOpt<=M)break;
 H=noOpt<next?noOpt:next;
}
if(JSON.stringify(result)!==JSON.stringify([[18,"4294836224","4294918144"],[19,"17179607040","17179705344"],[20,"68718952448","68718886912"]]))throw Error(JSON.stringify(result));
console.log({noOpt17,result});
