"use strict";
const primes=[3,5,7,11,13,17],P=255255,inc=[0,1,2,3,4,5,6,7,7,6,5,4,3,2,1,0];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const shapes=[];
let lower=Infinity;
for(let w=0;w<16384;w++){
 let z=[0],k=0;for(const a of inc)z.push(z.at(-1)+(a?((w>>k++&1)?a:-a):0));
 let lo=Math.min(...z);z=z.map(x=>x-lo);
 let T=z.reduce((a,b)=>a+b,0);lower=Math.min(lower,T);
 const masks=primes.map(p=>{
   let M=0;for(let u=0;u<p;u++){let t=0,bits=1;for(const a of z){t=(t+2*(u+a))%p;bits|=1<<t;}
   if(bits!==(1<<p)-1)M|=1<<u;}return M;});
 shapes.push({w,z,T,masks});
}

const pop=x=>{let k=0;while(x){x&=x-1;k++;}return k;};
for(let b=0;b<64;b++){
 const js=primes.map((p,j)=>[p,j]).filter(([p,j])=>b>>j&1), R=js.reduce((a,[p])=>a*p,1);
 const eligible=shapes.filter(a=>js.every(([p,j])=>a.masks[j])).sort((a,b)=>a.T-b.T||a.w-b.w);
 const a=eligible[0],dt=eligible[1].T-a.T,A=js.reduce((n,[p,j])=>n*pop(a.masks[j]),1);
 if(R===3||R===21){
   if(dt!==3||A!==1||a.w!==1639||String(eligible.filter(x=>x.T===a.T+3).map(x=>x.w))!=='12700')throw Error(R);
 }else if(dt<3||dt===3&&A<10)throw Error([R,dt,A]);
}
for(let k=1;k<=3;k++){
 let best=0,arg;
 for(const R of [3,21])for(let r=1;r<R;r++)if(gcd(r,R)===1){
   const w=R===3?3:9*r%21, q=R===3?2*r%3:Math.min(8*r%21,11*r%21);
   const cap=Math.floor(17*(w+(k-1)*R-q)/3), last=r+R*Math.floor((cap-r)/R);
   if(P/R*last>best){best=P/R*last;arg=[R,r];}
 }
 const ans=12155*(2+21*Math.floor((119*k-25)/21));
 if(best!==ans||String(arg)!=='21,2')throw Error([k,best,ans,arg]);
 console.log(k,best,best+1,arg);
}
