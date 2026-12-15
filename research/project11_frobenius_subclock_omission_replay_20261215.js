function build(g,d,t,q,delta){
 const n=g/d;
 if(q>n*t||q>delta||delta>d*q-Math.max(0,q-(n-1)*t))return null;
 let C=Array(t).fill(0),B=Array(t).fill(0),q0=q,delta0=delta-q;
 for(let i=0;i<t;i++){C[i]=Math.min(q0,n-1);q0-=C[i];}
 for(let i=0;i<t&&q0;i++,q0--)C[i]++;
 for(let i=0;i<t;i++){
  const hi=Math.min(g-1,d*C[i]);
  B[i]=C[i]+Math.min(delta0,hi-C[i]);delta0-=B[i]-C[i];
  if(B[i]<C[i])throw Error("invalid capacity");
 }
 if(delta0||q0)throw Error([g,d,t,q,delta]);
 return C.map((x,i)=>[x,B[i]]);
}
function test(){
 let allocations=0,fieldChecks=0;
 for(let g=2;g<=20;g++)for(let d=1;d<=g;d++)if(g%d===0)
 for(let t=1;t<=20;t++)for(let q=0;q<=g/d*t;q++)for(let delta=0;delta<=(g-1)*t;delta++){
  const z=build(g,d,t,q,delta);if(!z)continue;
  if(z.reduce((s,x)=>s+x[0],0)!==q||z.reduce((s,x)=>s+x[1],0)!==delta)throw Error("budget");
  allocations++;
 }
 for (const [g,F] of [[2,7],[3,11],[4,19],[5,37],[6,67]]) {
  const Q=1<<g,mul=(a,b)=>{let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&Q)a^=F;}return c;};
  const pow=(a,n)=>{let z=1;for(;n;n>>=1){if(n&1)z=mul(z,a);a=mul(a,a);}return z;};
  const rank=X=>{let b=Array(g).fill(0),s=0;for(let a of X)while(a){let j=31-Math.clz32(a);if(b[j])a^=b[j];else{b[j]=a;s++;break;}}return s;};
  for(let d=1;d<=g;d++)if(g%d===0){
   const E=Array.from({length:Q},(_,i)=>i),H=E.filter(x=>pow(x,1<<d)===x),n=g/d;
   const hb=[];for(const a of H)if(rank([...hb,a])>hb.length)hb.push(a);
   const eb=[];for(const a of E)if(rank([...eb,a].flatMap(x=>hb.map(y=>mul(x,y))))>d*eb.length)eb.push(a);
   if(eb.length!==n)throw Error("relative basis");
   for(let q=0;q<=n;q++)for(let z=q;z<=Math.min(g-1,d*q);z++){
    const seeds=eb.slice(0,q),extra=seeds.flatMap(x=>hb.map(y=>mul(x,y))), B=seeds.slice();
    for(const a of extra)if(B.length<z&&rank([...B,a])>B.length)B.push(a);
    if(rank(B)!==z||rank(B.flatMap(x=>H.map(y=>mul(x,y))))!==d*q)throw Error("span");
    fieldChecks++;
   }
  }
 }
 return {allocations,fieldChecks};
}
console.log(test());
