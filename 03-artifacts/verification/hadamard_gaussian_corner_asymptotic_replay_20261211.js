const assert=require('node:assert/strict');
const gcd=(a,b)=>b===0?a:gcd(b,a%b);
const oddLo=(a)=>a%2===1?a:a+1;
for(let Q=4;Q<=512;Q*=2){
 let small=0,by=Array(12).fill(0), independent=Array(12).fill(0);
 for(let a=1;a<Q;a+=2)for(let c=1;a+c<=Q;c+=2){
   let u=1;
   while(a*u+c<=Q&&(Q-a*u)%c)u++;
   if(a*u+c>Q)continue;
   const v=(Q-a*u)/c;
   if(a*c<=Q)small++;
   else by[Math.log2(gcd(u,v))]++;
 }
 for(let g=1;4*g*g<=Q;g*=2){
   const T=Q/(4*g*g);
   for(let x=1;x<=T;x+=2)for(let y=1;x*y<=T;y+=2){
     if(gcd(x,y)!==1)continue;
     for(let a=1;a*x+y<=Q/g;a+=2){
       const c=(Q/g-a*x)/y;
       if(Number.isInteger(c)&&oddLo(c)===c&&a*c>Q)independent[Math.log2(g)]++;
     }
   }
 }
 assert.deepEqual(by,independent);
 const total=small+by.reduce((a,b)=>a+b,0);
 console.log(Q,total,small,by.filter(Boolean).join(','));
}