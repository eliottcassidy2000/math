
function witness(k,B){
 const v=Array.from({length:B+1},(_,i)=>i**k), bank=new Map(), best={repeat:null,distinct:null}, a=[];
 const gcd=(x,y)=>y?gcd(y,x%y):x;
 function iter(l,s,n,cb){if(!l){cb(s,a);return}
   for(let i=n;i<=B;i++){a.push(i);iter(l-1,s+v[i],i,cb);a.pop()}
 }
 iter(k-1,0,1,(s,z)=>{let b=bank.get(s);if(!b)bank.set(s,[z.slice()]);else b.push(z.slice())});
 iter(k,0,1,(s,z)=>{
   const b=bank.get(s);if(!b)return;
   for(let w of b){
      if(w.some(q=>z.includes(q)))continue;
      const zall=[...z,...w];if(zall.reduce(gcd,0)!==1)continue;
      const top=Math.max(...zall);
      if(!best.repeat||top<best.repeat.top)best.repeat={top,z:z.slice(),w,s};
      if(new Set(zall).size===zall.length&&(!best.distinct||top<best.distinct.top))best.distinct={top,z:z.slice(),w,s};
   }
 });
 return best
}

const ck=(ok,m)=>{if(!ok)throw Error(m)};
const witnessTests=[witness(3,9),witness(4,12),witness(5,15)];
ck(witnessTests.map(o=>o.repeat.top).join(",")==="7,6,11","repeat minima");
ck(witnessTests.map(o=>o.distinct.top).join(",")==="9,12,15","distinct minima");
function raw(k,n,g,p,q){
 let K=BigInt(k),s=p**K;
 for(let j=1;j<=n;j++)s+=(p-BigInt(j)*q)**K-(p+BigInt(g+j)*q)**K;
 return s
}
let brackets=0,moments=0;
for(let k=3;k<=60;k++)for(let n=1;n<=36;n++){
 let N=BigInt(n*(n+1)),kN=BigInt(k)*N,c=BigInt((k-1)*(k-2)),d=BigInt(12*k);
 ck(raw(k,n,0,kN*d+c,d)>0n,"strict upper bound");
 let bot=d*kN+c,lp=kN*bot*bot+c*d*kN*kN,lq=bot*bot;
 ck(raw(k,n,0,lp,lq)<0n,"strict lower bound");
 brackets++;
}
for(let n=1n;n<=16n;n++)for(let g=0n;g<=36n;g++)for(let j=-9n;j<=4n;j++){
 let M=n*(n+g+1n),x=3n*M+g+j,B=4n*g*g+(18n*j-1n)*g+12n*j*j;
 const f=(18n*j-1n)*M*M+B*M+2n*(g+j)**3n;
 ck(f===2n*raw(3,Number(n),Number(g),x,1n),"reflect to quartic");
 ck(B*B+8n*(1n-18n*j)*(g+j)**3n===16n*g**4n+(1n-12n*j*(j+1n))*g*g+8n*j**3n,"quartic cancellation");
 moments++;
}
function sqrt(x){
 if(x<0n) return -1n;
 let z=BigInt(Math.floor(Math.sqrt(Number(x))));
 while(z*z>x)z--;
 while((z+1n)*(z+1n)<=x)z++;
 return z
}
let squares=0,positiveM=0,balances=[];
for(let t=1n;t<=120n;t++){
 let s=-3n*t*(t-1n)/2n,A=1n+18n*t,ub=sqrt(s*s+8n*t**3n);
 for(let g=t+1n;g<=ub;g++){
   let D=(4n*g*g+s)**2n+g*g-s*s-8n*t**3n,z=sqrt(D);
   if(z<0n||z*z!==D)continue;squares++;
   let B=4n*g*g-A*g+12n*t*t;
   for(let v of new Set([B+z,B-z])){
     if(v<=0n||v%(2n*A))continue;const M=v/(2n*A);positiveM++;
     let R=(g+1n)**2n+4n*M,w=sqrt(R);
     if(w*w===R&&w>g+1n&&(w-g-1n)%2n===0n)balances.push([t,g,(w-g-1n)/2n].map(String));
   }
 }
}
ck(!balances.length,"bounded cubic-gap controls");
console.log(JSON.stringify({witnessTests,brackets,moments,squares,positiveM,balances}));
