// Verify sharpness of the full prime-power marked overlap test termwise.
const binom=(n,r)=>{let x=1n;for(let i=1;i<=r;i++)x=x*BigInt(n-i+1)/BigInt(i);return x};
const vp=(n,p)=>{let e=0;while(n%p===0n){n/=p;e++;}return e};
let checks=0;
for(const p of [2n,3n,5n,7n,11n,13n])for(let j=1;j<=150;j++){
 let v=Infinity;
 for(let i=1;i<=j;i++)v=Math.min(v,i+vp(binom(j,i),p));
 if(v!==1+vp(BigInt(j),p))throw Error([p,j,v]);
 for(let k=1;k<=10;k++)for(let a=0;a<=k;a++){
  const predicted=a+1+vp(BigInt(j),p)>=k;
  const actual=v+a>=k;
  if(predicted!==actual)throw Error([p,j,k,a]);
  checks++;
 }
}
console.log(checks+" coefficient/depth checks");