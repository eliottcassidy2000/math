for(const [q,p,D] of [[2,2,8],[3,3,3],[4,2,4],[5,5,5]]){
 const N=q**D, plus=(a,b)=>q===4?a^b:(a+b)%q;
 const mul=(a,b)=>{if(q!==4)return a*b%q;let v=0;while(b){if(b&1)v^=a;b>>=1;a<<=1;if(a&4)a^=7}return v;};
 const decode=x=>Array.from({length:D},(_,i)=>Math.floor(x/q**i)%q);
 const encode=a=>a.reduceRight((s,x)=>q*s+x,0);
 const log=j=>{let m=1,s=0;while(m<j){m*=p;s++;}return s;};
 for(let k=1;k<=D;k++){
  const seen=new Uint8Array(N);let mx=0;
  const steps=[[1,1]];for(let i=k;i<D;i++)for(let a=1;a<q;a++)steps.push([i,a]);
  for(let x=q**0;x<N;x++)if(!seen[x]){
   const a=decode(x),j=D-a.findIndex(i=>i!==0),list=[x];seen[x]=1;
   for(let i=0;i<list.length;i++){const a=decode(list[i]);for(const [f,b] of steps){
     const y=encode(a.map((z,g)=>g<f?z:plus(z,mul(a[g-f],b))));
     if(!seen[y]){seen[y]=1;list.push(y);}
   }}
   const w=q**Math.max(0,j-k)*p**log(Math.min(j,k));if(list.length!==w)throw Error("orbit");
   if(j>1)mx=Math.max(mx,w);
  }
  const h=k===1?q:p;if(2*mx-h!==2*q**(D-k)*p**log(k)-h)throw Error("max");
 }
}
console.log("Explicit module orbits verified over F2, F3, F4, F5.");
