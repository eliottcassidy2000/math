
const C=(n,k)=>{if(k<0||k>n)return 0n;let u=1n;for(let j=1;j<=k;j++)u=u*BigInt(n-j+1)/BigInt(j);return u;};
const reg=new Map();
function regular(n,d){
 const k=n+':'+d;if(reg.has(k))return reg.get(k);
 const memo=new Map();
 function f(t,h){
  if(t===n)return h[d]===n?1n:0n;
  const z=t+':'+h.join(',');if(memo.has(z))return memo.get(z);
  let sum=0n,x=new Array(d+1).fill(0);
  function alloc(i,need,w){
   if(i===d){
    if(need)return;
    const H=h.map((v,j)=>v-x[j]+(j?x[j-1]:0));
    for(let j=0;j<d;j++)if(j+n-t-1<d&&H[j])return;
    sum+=w*f(t+1,H);return;
   }
   for(let u=0;u<=Math.min(h[i],need);u++){x[i]=u;alloc(i+1,need-u,w*C(h[i],u));}
  }
  alloc(0,d,1n);memo.set(z,sum);return sum;
 }
 const a=Array(d+1).fill(0);a[0]=n;const u=f(0,a);reg.set(k,u);return u;
}
function laws(n){
 const L=Array(n*n+1).fill(0n),B=L.slice();
 for(let k=0;k<=n;k++){
  let z=0n;for(let a=1;a<=n;a++)for(let b=1;a+b<=n;b++)z+=BigInt((-1)**(a+b))*C(n,a)*C(n-a,b)*C(n-a-b,k-a)**BigInt(n);
  L[k*n]=2n*z;
 }
 for(let r=1;r<n;r++){const h=n-r,w=C(n,r)**2n;
  for(let e=0;e<=r;e++)for(let f=0;f<=h;f++)if(!((e===r&&f===0)||(e===0&&f===h)))B[r*h+r*e+h*f]+=w*regular(r,e)*regular(h,f);
 }
 return [L,B];
}
function check(n){
 const [L,B]=laws(n), l=L.map(()=>0n),b=l.slice();
 for(let K=0;K<2**(n*n);K++){
  const at=(i,j)=>(K>>>(i*n+j))&1,R=Array(n).fill(0),C=R.slice();
  let T=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++){R[i]+=at(i,j);C[j]+=at(i,j);T+=at(i,j);}
  const same=x=>x.every(i=>i===x[0]), exc=x=>x.includes(0)&&x.includes(n);
  if(same(R)&&exc(C)||same(C)&&exc(R))l[T]++;
  else if(new Set(R).size===2&&new Set(C).size===2){
   const a=Math.min(...R),z=Math.min(...C);
   if(R.filter(x=>x===a).length+C.filter(x=>x===z).length===n&&R.every((x,i)=>C.every((y,j)=>x===a&&y===z?!at(i,j):x!==a&&y!==z?at(i,j):true)))b[T]++;
  }
 }
 if(L.some((x,i)=>x!==l[i])||B.some((x,i)=>x!==b[i]))throw Error('wrong census '+n);
 return [n,Number(L.reduce((x,y)=>x+y,0n)),Number(B.reduce((x,y)=>x+y,0n))];
}
function ratio(n,t){const c=1+(2*Math.log(n)+t)/n,p=c/n;return Math.exp(Math.log(p/(n*(1-p)))+n*Math.log((n-1)*p/(1-p)));}
console.log(JSON.stringify({checks:[2,3,4].map(check),n8:laws(8).map(x=>x.reduce((a,b)=>a+b,0n).toString()),critical:[64,256,1024,4096,65536].map(n=>[n,...[-1,0,1].map(t=>ratio(n,t))])}));