'use strict';
{

function v(n,p){let i=0;while(n%p===0){n/=p;i++;}return i;}
function gcd(a,b){return b===0?Math.abs(a):gcd(b,a%b);}
function run(e,p){const n=3*e+1,m=n>>1,D=e%2?(e+3)/2:(e+6)/2,E=n%2?3:1;let val=0,H=[[0,0]];
 for(let t=1;t<=m;t++){
  val+=v(m-t+1,p)-v(t,p)+v(D+3*(t-1),p)-v(E+2*(t-1),p);
  while(H.length>1){
   const [x,y]=H.at(-2),[w,z]=H.at(-1);
   if((z-y)*(t-w)<(val-z)*(w-x))break;H.pop();
  }H.push([t,val]);
 }
 return {m,H};
}

let cases=0,coeff=0;
for(let p=5;p<=100;p++){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 for(let r=1;p**r<=150000;r++){
  const n=p**r;if(n%3!==1||n%9===1)continue;
  const e=(n-1)/3,H=[[0,0]], mj=[], aj=[];
  for(let j=1;j<=r;j++){
   const P=p**j,c=Array.from({length:18},(_,i)=>i).find(c=>(c*P+1)%18===0);
   const m=(P-1)/2,a=(1+c*P)/18; mj.push(m);aj.push(a);
   if(a>m)H.push([m,-H.length]);
  }
  const m=mj.at(-1);if(H.at(-1)[0]!==m)H.push([m,H.at(-1)[1]]);
  const got=run(e,p);if(JSON.stringify(got.H)!==JSON.stringify(H))throw Error(JSON.stringify({p,r,e,H,got}));
  let val=0,D=(n+17)/6;
  for(let t=0;t<=m;t++){
   if(t>0)val+=v(m-t+1,p)-v(t,p)+v(D+3*(t-1),p)-v(3+2*(t-1),p);
   const w=mj.reduce((s,k,i)=>{const u=t%(2*k+1);return s+ +(u>=aj[i])- +(u===k);},0);
   if(val!==w)throw Error("coefficient");
   coeff++;
  }
  cases++;
 }
}
console.log({cases,coeff});

}
{

const v=n=>{let k=0;for(;n%3===0;n/=3)k++;return k;};
const gcd=(a,b)=>b===0?Math.abs(a):gcd(b,a%b);
for(const [p,r,B] of [[7,5,[24,147,8232]],[31,4,[15,14880,446865]]]){
 const n=p**r,e=(n-1)/3,m=(n-1)/2,H=[[0,0]];
 let a=0;
 for(let t=1;t<=m;t++){
 a+=1+v(n-2*t+1)+v(n-2*t+2)-v(t);
 while(H.length>1){
  const [x,y]=H.at(-2),[z,w]=H.at(-1);if((w-y)*(t-z)<(a-w)*(z-x))break;H.pop();
 }H.push([t,a]);
 }
 const lim=B[0]+B[1],D=[];
 for(let i=1;i<H.length;i++){
  const w=H[i][0]-H[i-1][0],g=gcd(w,H[i][1]-H[i-1][1]);
  if(w/g<=lim)D.push(...Array(g).fill(w/g));
 }
 let bits=1n;const mask=(1n<<BigInt(lim+1))-1n;
 for(const j of D)bits=(bits|(bits<<BigInt(j)))&mask;
 if([B[0],B[1],lim].some(j=>Boolean(bits>>BigInt(j)&1n)))throw Error("surviving proper degree");
 console.log({p,r,e,m,blocks:B,small3blocks:D,limit:lim});
}

}