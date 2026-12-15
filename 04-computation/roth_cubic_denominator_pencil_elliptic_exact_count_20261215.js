const mod=(x,p)=>(x%p+p)%p;
const ev=(f,x,p)=>f.reduceRight((a,b)=>mod(a*x+b,p),0);
const D=[2560,-2976,-1331,-48,4];
function prime(p){if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;}
function gcd(a,b,p){const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};while(b.length){let x=1;while(mod(x*b.at(-1),p)!==1)x++;for(let j=a.length-1;j>=b.length-1;j--){let z=mod(a[j]*x,p);for(let l=0;l<b.length;l++)a[j-b.length+1+l]=mod(a[j-b.length+1+l]-z*b[l],p);}const y=trim(a);a=b;b=y;}return a.length-1;}
let cases=0,out=[];
for(let p=7;p<550;p++)if(prime(p)&&p!==71&&p!==83&&gcd(D.map(a=>mod(a,p)),D.slice(1).map((a,i)=>mod(a*(i+1),p)),p)===0){
 const chi=Array(p).fill(-1);chi[0]=0;for(let a=1;a<p;a++)chi[a*a%p]=1;
 const points=p+2+Array.from({length:p},(_,c)=>chi[ev(D,c,p)]).reduce((a,b)=>a+b);
 let good=0,pro=0;
 for(let c=0;c<p;c++){
  const Q=[-1-6*c,-12+11*c,4-6*c,c];
  const has=Array.from({length:p-1},(_,i)=>i+1).some(t=>!ev(Q,t,p));
  if(!has){good++;if(mod(Q[0],p)&&mod(Q[3],p))pro++;}
 }
 const extras=+(chi[10%p]===-1) + +(chi[142%p]===-1);
 if(3*pro!==points||3*(good-extras)!==points)throw Error(JSON.stringify({p,good,pro,points,extras}));
 if([11,13,31,101].includes(p))out.push([p,good,pro,points]);cases++;
}
console.log(JSON.stringify({cases,out}));