
function gcd(a,b){return b?gcd(b,a%b):a;}
function rational(n,d){const q=gcd(n,d);return [n/q,d/q];}
function add([a,b],[c,d]){return rational(a*d+c*b,b*d);}
function val(p,h){
 const Q=p**h;
 const sq=new Float64Array(Q),cu=new Float64Array(Q),norm=new Float64Array(Q),pre=new Float64Array(Q),out=new Float64Array(Q);
 for(let x=0;x<Q;x++){sq[x*x%Q]++;cu[x*x*x%Q]++;}
 for(let x=0;x<Q;x++)if(sq[x])for(let y=0;y<Q;y++)if(sq[y])norm[(x+y)%Q]+=sq[x]*sq[y];
 for(let m=0;m<Q;m++)for(let t=0;t<Q;t++)if(norm[t])pre[(4*m*m*m+6*m*t)%Q]+=norm[t];
 for(let u=0;u<Q;u++)if(pre[u])for(let v=0;v<Q;v++)if(cu[v])out[(u+v)%Q]+=pre[u]*cu[v];
 let ans=0n;for(const u of out){if(!Number.isSafeInteger(u))throw Error("finite count");ans+=BigInt(u)**2n;}
 return rational(ans,BigInt(Q)**7n);
}
function moments(p){
 const P=BigInt(p), a=Array(p).fill(0n);for(let x=0;x<p;x++)a[x*x*x%p]++;
 function conv(q,r){const t=Array(p).fill(0n);for(let i=0;i<p;i++)for(let j=0;j<p;j++)t[(i+j)%p]+=q[i]*r[j];return t;}
 const b=Array(p).fill(0n);for(let i=0;i<p;i++)b[4*i%p]=a[i];let c=conv(a,a), out=[];
 for(let m=2n;m<=4n;m++){out.push(P*c[0]-P**m);c=conv(c,b);}
 return out;
}
function predicted(p,h){
 const P=BigInt(p), E=p%4===1?1n:-1n;
 let L=[1n,1n];
 if(p===2||p===3){
  for(let j=1;j<=h;j++){
   const k=BigInt(Math.floor((j-1)/3)),b=(j-1)%3+1;
   if(b===1)continue;
   const n=p===2?1n:b===2?324n:2n,d=p===2?(b===2?8n:16n):729n;
   L=add(L,[n,d*P**(5n*k)]);
  }
  return L;
 }
 const [M2,M3,M4]=moments(p);
 for(let j=1;j<=h;j++){
  const k=BigInt(Math.floor((j-1)/3)),b=(j-1)%3+1, z=P**(5n*k);
  if(b===1){
   const t=E===1n?(2n*k+1n)*(P-1n):P+1n;
   L=add(L,[t*t*M2+2n*E*t*M3+M4,P**6n*z]);
  }else{
   let t=E===1n?P+(2n*k+BigInt(b-1))*(P-1n):b===2?1n:P;
   L=add(L,[(P-1n)*t*t,P**BigInt(b+5)*z]);
  }
 }
 return L;
}
let checked=0;
for(const [p,H] of [[2,9],[3,6],[5,4],[7,3],[11,2],[13,2],[17,2],[19,2],[23,2],[29,2],[31,2]])for(let h=0;h<=H;h++){
 const a=val(p,h),b=predicted(p,h);if(String(a)!==String(b))throw Error(JSON.stringify([p,h,a.map(String),b.map(String)]));checked++;
}
console.log({checked, p2:"37/31",p3:"526/363"});
