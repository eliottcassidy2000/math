const P=[3,5,7,11,13],L=15015,I=[0,1,2,3,4,5,5,4,3,2,1,0];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const W=Array.from({length:1024},(_,w)=>{
 let z=[0],j=0;for(const t of I)z.push(z.at(-1)+(t?((w>>j++&1)?t:-t):0));let h=Math.min(...z);z=z.map(x=>x-h);
 return {w,z,T:z.reduce((a,b)=>a+b,0), masks:P.map(p=>Array.from({length:p},(_,s)=>Array.from({length:p},(_,m)=>{let t=0,A=1;for(const x of z){t=(t+2*(m+s*x))%p;A|=1<<t;}return A!==(1<<p)-1;}).reduce((a,x,m)=>a+(x?(1<<m):0),0)))};
});
const pass=(v,s,m)=>P.every((p,i)=>v.masks[i][s%p]>>(m%p)&1);
let bad=[],ties=[],checks=0,cut=0;
for(let r=1;r<=L;r++){
 const D=gcd(r,L),a=W[r%3?87:155];let m=D;while(!pass(a,r,m))m+=D;
 if(m>L)throw Error("CRT");
 cut=Math.max(cut,13*(m-D));
 for(let s=r;s<=13*(m-D);s+=L){
  let best=s*a.T+13*m,out=[[a.w,m]];
  for(const b of W){
   if(b===a||!P.every((p,i)=>b.masks[i][r%p]))continue;
   if(b.T<=a.T)throw Error("bad slope");
   for(let j=D;s*b.T+13*j<=best;j+=D){
    checks++;if(!pass(b,r,j))continue;
    let score=s*b.T+13*j;
    if(score<best){best=score;out=[];}out.push([b.w,j]);break;
   }
  }
  if(out[0][0]!==a.w)bad.push({s,value:2*best,prior:2*(s*a.T+13*m),out});
  else if(out.length>1)ties.push({s,value:2*best,out});
 }
}
bad.sort((a,b)=>a.s-b.s);ties.sort((a,b)=>a.s-b.s);
const direct=s=>{let score=Infinity,w=[];for(const b of W){for(let m=1;m<=L&&s*b.T+13*m<=score;m++){if(!pass(b,s,m))continue;const k=s*b.T+13*m;if(k<score){score=k;w=[];}w.push([b.w,m]);break;}}return [2*score,w];};
const support=Array.from(new Set(bad.flatMap(x=>x.out.map(y=>y[0])))).sort((a,b)=>a-b);
console.log(JSON.stringify({cut,checks,miss:bad.length,ties:ties.length,support,last:bad.at(-1),last3:bad.filter(x=>x.s%3===0).at(-1),direct:[1,6435,11011,16016,16017].map(s=>[s,direct(s)])}));
