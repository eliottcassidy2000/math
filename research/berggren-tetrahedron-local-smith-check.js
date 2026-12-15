const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const v=(p,x)=>{if(!x)return Infinity;let k=0;while(x%p===0n){x/=p;k++;}return k;};
const assert=(x)=>{if(!x)throw Error("check failed");};
let triples=0,locals=0;
for(let m=2n;m<=100n;m++)for(let n=1n;n<m;n++){
 if((m-n)%2n===0n||gcd(m,n)!==1n)continue;
 const q=(u,w)=>[u*u,u*w,w*w], q0=q(m,n);
 const c=[q(2n*m-n,m),q(2n*m+n,m),q(m+2n*n,n)].map(x=>x.map((y,i)=>y-q0[i]));
 const two=[];
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)
  two.push(c[i][a]*c[j][b]-c[i][b]*c[j][a]);
 const [A,B,C]=c, det=A[0]*(B[1]*C[2]-B[2]*C[1])-A[1]*(B[0]*C[2]-B[2]*C[0])+A[2]*(B[0]*C[1]-B[1]*C[0]);
 assert(det===-8n*m*n*n*(m-n)**2n*(m+n)); triples++;
 for(const p of [2n,3n,5n,7n,11n,13n,17n,257n,65537n]){
  const d1=Math.min(...c.flat().map(x=>v(p,x)));
  const d2=Math.min(...two.map(x=>v(p,x)));
  const w=[d1,d2-d1,v(p,det)-d2];
  let expected=[0,0,0];
  if(p===2n)expected=[0,1+v(p,n),2+v(p,m)+v(p,n)];
  else if((n*(m-n))%p===0n)expected=[0,v(p,n*(m-n)),v(p,n*(m-n))];
  else if((m*(m+n))%p===0n)expected=[0,0,v(p,m*(m+n))];
  assert(w.every((x,i)=>x===expected[i]));locals++;
 }
}
console.log({triples,locals});
