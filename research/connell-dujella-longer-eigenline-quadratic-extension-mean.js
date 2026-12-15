'use strict';
console.log((()=>{
let checks=0;const mod=(x,m)=>(x%m+m)%m;
const inv=(a,m)=>{for(let b=1;b<m;b+=2)if(a*b%m===1)return b;throw Error("inverse")};
const v=x=>x===0?Infinity:Math.log2(Math.abs(x)&-Math.abs(x));
function lines(n){const M=2**n;return [...Array.from({length:M},(_,y)=>[1,y]),...Array.from({length:M/2},(_,x)=>[2*x,1])]}
for(let n=3;n<=5;n++){const M=2**n;
 for(let p=3;p<M;p+=4)for(let a=1;a<M;a+=8)for(let b=0;b<M;b+=2)for(let c=0;c<M;c+=8){
  const d=mod((p+b*c)*inv(a,M),M);const f=v(((a-1)*(d-1)-b*c)/2),g=v(((a+1)*(d+1)-b*c)/2);
  for(let i=3;i<=n;i++)for(let j=2;j<=n;j++){const l=Math.max(i,j),m=Math.min(i,j),u=i>=j?1:-1;
   const C=mod(p+1,2**m)===0?lines(l).filter(([x,y])=>mod((a-u)*x+b*y,2**l)===0&&mod(c*x+(d-u)*y,2**l)===0).length:0;
   if(C!==2*Number(f>=i&&g>=j))throw Error(JSON.stringify({p,a,b,c,d,i,j,C,f,g}));checks++;
  }
 }
}
return checks;
})());
