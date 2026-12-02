'use strict';
const B=j=>1n<<BigInt(j);
function F(u){let f=0n;for(;u;u>>=1n)if(!(u&1n))f+=(u>>1n)+(u>>1n&1n);return f;}
const P=u=>37n+71n*u+23n*(F(u)+(u&1n));
function rev(y,j){let z=0n;for(;j--;y>>=1n)z=2n*z+(y&1n);return z;}
const U=(x,y,j,c=12n)=>(16n*x+c+1n)*B(j)-1n-rev(y,j);
const box=(x,y,j)=>[12n,5n,10n,3n].map(c=>P(U(x,y,j,c)));

const OK=(x,m='check')=>{if(!x)throw Error(m);};
const mod=(x,m)=>(x%m+m)%m;
const min=(a,b)=>a<b?a:b, max=(a,b)=>a>b?a:b;
function gcd(a,b){return b?gcd(b,a%b):a;}
function inv(a,m){if(m===1n)return 0n;let [r,s,u,v]=[a,m,1n,0n];while(s){let q=r/s;[r,s,u,v]=[s,r%s,v,u-q*v];}return mod(u,m);}
const fl=n=>n.toString(2).length;
const a=t=>30n*B(t)+3n;
// k=pk+2i, z=pz+2l, with z determined by the linear carry equation.
function* lines(A,C,D,lo,hi,zmin){
 const M=2n*C;
 for(const pk of [0n,1n])for(const pz of [0n,1n]){
  const rhs=C*pz+pz-A*pk-pk-D,g=gcd(2n*A,M);
  if(rhs%g)continue;
  const period=M/g,i0=mod((rhs/g)*inv(2n*A/g,period),period);
  const step=2n*period;let k=pk+2n*i0;
  let kl=lo;
  // z>=zmin iff A*k+pk+D-pz>=C*zmin.
  const need=C*zmin-pk-D+pz;
  if(need>0n)kl=max(kl,(need+A-1n)/A);
  if(k<kl)k+=((kl-k+step-1n)/step)*step;
  if(k>hi)continue;
  yield {k,step,last:(hi-k)/step,z:k=>(A*k+pk+D-pz)/C};
 }
}
function* panels(H,R,heightWindow=true){
 if(H<1n||H%2n!==1n||R%2n||H+R<1n)return;
 for(let j=1;B(j)*28n*71n<=H;j++){
  const b=B(j);
  if(heightWindow&&b>=max(R,-R)+2n && (H<1000n*b*b||H>11000n*b*b))continue;
  function* emit(A,C,D,lo,hi,zmin,xy,tag){
   for(const line of lines(A,C,D,lo,hi,zmin)){
    yield {j,...line,xy:i=>{let k=line.k+i*line.step;return xy(line.z(k),k);},tag};
   }
  }
  // X even, Y odd. X=2z, Y=2k+1.
  if((71n*33n*(b/2n)-R)%23n===0n){
   const d=(71n*33n*(b/2n)-R)/23n+BigInt(j===1);
   yield* emit(33n,33n,d,0n,b/2n-1n,1n,(z,k)=>[2n*z,2n*k+1n],'even');
  }
  // X odd, Y even. X+1=(2z+1)2^s, Y=(2k+1)2^t.
  for(let t=1;t<j;t++){
   const V=(15n*B(t+1)+3n)*B(j-t-1),extra=Number(t===j-1);
   if((71n*V-R)%23n)continue;
   for(let s=1;B(s)*b*71n*8n<=H;s++){
    const d=15n*(B(t)-B(s))+(71n*V-R)/23n+BigInt(extra);
    yield* emit(a(t),a(s),d,0n,(b/B(t)-2n)/2n,0n,(z,k)=>[(2n*z+1n)*B(s)-1n,(2n*k+1n)*B(t)],[s,t]);
   }
  }
 }
}
// Choose from three consecutive pieces of an increasing stream, not by residues.
function ternaryFind(end,target,value){
 let l=0n,h=end;
 while(h-l>=3n){
  const q=(h-l)/3n,m=l+q,n=h-q,f=value(m),g=value(n);
  if(target===f)return m;if(target===g)return n;
  if(target<f)h=m-1n;else if(target<g){l=m+1n;h=n-1n;}else l=n+1n;
 }
 for(let i=l;i<=h;i++)if(value(i)===target)return i;
 return null;
}
function solve(H,R){
 let out=[];
 for(const p of panels(H,R)){
  const res=ternaryFind(p.last,H,i=>{const [x,y]=p.xy(i);return P(U(x,y,p.j));});
  if(res===null)continue;
  const [x,y]=p.xy(res);
  const old=box(x,y,p.j),next=box(x+1n,y-1n,p.j);
  OK(next.every((v,i)=>v-old[i]===R),'all corners move');
  out.push({j:p.j,x,y,tag:p.tag,h:old[0],g:[old[1]-old[0],old[2]-old[0]]});
 }
 return out;
}

function lowest(cap,R){
 let best=null;
 for(const p of panels(cap,R,false)){
  const [x,y]=p.xy(0n),h=P(U(x,y,p.j));
  if(h<=cap&&(!best||h<best.h)){
   const prev=box(x,y,p.j),next=box(x+1n,y-1n,p.j);
   OK(next.every((v,i)=>v-prev[i]===R),'least count: all corners');
   best={h,j:p.j,x,y,tag:p.tag,guards:[prev[1]-h,prev[2]-h]};
  }
 }
 return best;
}
let n=0;
for(let j=1;j<=7;j++)for(let x=1n;x<=40n;x++)for(let y=1n;y<B(j);y++){
 if(!((x+y)&1n))continue;
 const h=P(U(x,y,j)),r=P(U(x+1n,y-1n,j))-h;
 OK(solve(h,r).some(d=>d.j===j&&d.x===x&&d.y===y),'exhaustive inverse regression');
 n++;
}
const show=x=>JSON.stringify(x,(_,v)=>typeof v==='bigint'?v.toString():v);
for(const [r,h] of [[2n,260525225n],[4672n,91515215n],[-58n,16090780309n],[46n,82626137n]]){
 const f=lowest(10n**28n+1n,r);
 OK(f.h===h&&solve(h,r).length>0,'least-height certificate');
 OK(lowest(h-2n,r)===null,'no smaller start');
 console.log(show({r,...f}));
}
OK(solve(999995329n,4672n).length===0,'old start absent from adjacent carry family');
OK(solve(1000000001n,-4672n).length===0,'old cap absent from forward adjacent carry family');
console.log(n+' exhaustive small forward carries inverted.');
