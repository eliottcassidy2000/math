'use strict';
const ck=(b,s)=>{if(!b)throw Error(s);};
const eq=(a,b,s)=>ck(JSON.stringify(a)===JSON.stringify(b),s);
const mod=(x,n)=>(x%n+n)%n,R=n=>Array.from({length:n},(_,i)=>i);
for(const q of [3,4,6,7]){
 let hist=Array(q).fill(0);
 for(const a of R(q))for(const b of R(q))for(const c of R(q)) if(a!==1&&a!==b&&b!==c&&c!==0)hist[b]++;
 eq(hist,R(q).map(j=>j<2?(q-1)*(q-2):(q-2)**2),'pinned pentagon');
}
const last=[];
for(let m=3;m<=9;m++){
 const D=new Set(),Q=27,f=R(Q).find(a=>mod(a*2**m,Q)===1);
 for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)for(let c=b+1;c<m;c++)D.add(mod(f*(9*2**a+3*2**b+2**c),Q));
 last.push(D.size);
 if(m===8)eq(R(Q).filter(x=>x%3&&!D.has(x)),[25],'last missed unit');
}
eq(last,[1,4,7,11,15,17,18],'sharp clock');
let x=473;const word=[];for(let i=0;i<9;i++){word.push(x%2);x=x%2?(3*x+1)/2:x/2;}
eq([word,x],[[1,0,1,1,0,0,0,0,0],25],'marked input');
for(let h=1;h<=6;h++){
 const m=(h-1)*4+2,q=3**h, f=2**m;
 for(const res of R(q).filter(x=>x%3)){
  let z=mod(f*res,q),top=m,nu=q,pos=[];
  for(let i=h;i>=1;i--){
   let j=top-1;for(;j>=top-(i===1?2:4);j--){
    const u=mod(z-2**j,nu);if(u%3===0&&(i===1||u%9!==0)){z=u/3;break;}
   }
   ck(j>=top-(i===1?2:4),'greedy placement');pos.unshift(j);top=j;nu/=3;
  }
  eq(mod(pos.reduce((s,j,i)=>s+3**(h-1-i)*2**j,0),q),mod(f*res,q),'greedy image');
 }
}
const N=7560, tau=new Array(N+1).fill(0),sigma=tau.slice();
for(let d=1;d<=N;d++)for(let n=d;n<=N;n+=d){tau[n]++;sigma[n]+=d;}
let u=0,s=0,t=1;
for(let n=1;n<=N;n++){
 const hc=tau[n]>u,sa=sigma[n]*t>s*n;ck(hc===sa||n===7560&&hc,'first record separation');
 if(hc)u=tau[n];if(sa){s=sigma[n];t=n;}
}
eq([tau[5040],tau[7560],sigma[5040],sigma[7560]],[60,64,19344,28800],'exact separation');
console.log('Pinned color fibers, three-odd reach, greedy clocks and strict divisor records pass.');