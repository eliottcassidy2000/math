"use strict";
const A=-15745932530829089880n,B=24028219957095969426339278400n;
const disc=A*A-B-64n*A*A*A-432n*B*B+72n*A*B;
const v2=n=>{let i=0;while(n%2===0){i++;n/=2;}return i;};
let h={}, l=0, total=0, hist=[], verifyLocal=0;
for(let p=3;p<=20000;p+=2){
 let ok=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){ok=false;break;}
 if(!ok||disc%BigInt(p)===0n)continue;
 const mod=z=>(z%p+p)%p, a=Number(A%BigInt(p)),b=Number(B%BigInt(p)),chi=new Int8Array(p).fill(-1);chi[0]=0;
 for(let x=1;x<p;x++)chi[x*x%p]=1;
 let s=0;for(let x=0;x<p;x++)s+=chi[mod(x*x+4*(x*x%p*x+a*x+b))];
 const el=v2(p+1+s),tw=v2(p+1-s),t=Math.min(el,tw);
 if(p%4===1&&t!==2)throw Error(JSON.stringify([p,el,tw]));
 if(p%4===3&&(t>1+v2(p+1)||t<3))throw Error(JSON.stringify([p,el,tw]));
 if(p%4===3)verifyLocal++;
 h[t]=(h[t]||0)+1;l+=t;total+=2**t;
}
if(Object.values(h).reduce((t,v)=>t+v,0)===0)throw Error();
console.log({count:Object.values(h).reduce((t,v)=>t+v,0),h,l,total,verifyLocal});
