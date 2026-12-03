'use strict';

function make(order){
 const r=order.length,n=r+1,K=3**n, p=Array.from({length:n},(_,q)=>3**q);
 const next=Array.from({length:4},()=>Array.from({length:K},()=>[]));
 const good=[];
 for(let s=0;s<K;s++){
  const a=p.map(x=>Math.floor(s/x)%3);
  if(a.every((x,j)=>x===1||x===0&&(!j||j===r||order[j-1]===0&&order[j]===1)))good.push(s);
  for(let z=0;z<4;z++)for(let j=0;j<n;j++){
   if(j&&a[j]===0&&!(z&(1<<order[j-1])))continue;
   const t=j<r&&(z&(1<<order[j]))?2:1;
   next[z][s].push(s+(t-a[j])*p[j]);
  }
 }
 return w=>{let a=new Float64Array(K),b=new Float64Array(K);a[0]=1;
  for(const z of w){b.fill(0);const move=next[z];for(let i=0;i<K;i++)if(a[i])for(const j of move[i])b[j]+=a[i];[a,b]=[b,a];}
  return good.reduce((s,k)=>s+a[k],0);
 };
}
const L=make([1]),U=make([0,1]),V=make([1,0]);const Lpair=w=>[L(w),U(w)+V(w)];
const delta=([l,u])=>u-7*l;
const info={};let hits=[];
for(let h=0;h<=9;h++){
 let a=0,b=0,c=0,g=0,f=0;const lim=1<<(2*h);
 for(let j=0;j<lim;j++){
  const w=Array.from({length:h},(_,i)=>(j>>(2*i))&3);
  const z0=Lpair(w.concat(3));
  if(delta(z0)!==0)continue;a++;
  const z1=Lpair(w.concat(3,1));
  if(delta(z1)!==0)continue;b++;
  const z2=Lpair(w.concat(3,1,3));
  if(delta(z2)!==0)continue;c++;
  const z3=Lpair(w.concat(3,1,1));
  if(delta(z3)!==0)continue;g++;
  const alpha=z0[0], beta=(z1[0]-alpha)/2, e=z1[0]-z2[0], ch=(z3[0]-alpha-6*beta-e)/2;
  if(beta>0){f++;if(hits.length<50)hits.push([w.join(""),alpha,beta,ch,e]);}
 }
 info[h]=[a,b,c,g,f];
}
if (hits.length||JSON.stringify(info[9])!=="[161,12,12,0,0]")throw Error("prefix census");console.log({info,hits});