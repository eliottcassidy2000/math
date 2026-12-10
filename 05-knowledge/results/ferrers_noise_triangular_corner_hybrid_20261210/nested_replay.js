function triResidual(n,h,Q){
 const pi=1-1/Q, x=Q**(-h);let num=0;
 for(let i=1;i<=n;i++){
  if(i<=n-h){
   for(let r=1;r<=Math.min(i,h);r++)num+=pi*x*(1-Q**(-(n-i-h-1+r)));
   if(i>h)num+=x*(1-Q**(-(i-h)))*(1-Q**(-(n-i)));
  }else{
   for(let j=1;j<=n-i;j++)num+=pi*x*(1-Q**(-(i-h-1+j)));
  }
 }
 for(let r=1;r<=n;r++){
  const m=n-r-Math.max(0,h+1-r);
  num-=Q*(Q**(m-n)-Q**(-n))-2*m*(Q-1)*Q**(-n);
 }
 return num;
}
function walsh(n,h,shape){
 let edges=[];for(let a=1;a<=n;a++)for(let b=a+1;b<=n;b++)edges.push([a,b]);
 const T=1<<edges.length,F=new Float64Array(T);
 const parity=u=>{let b=0;for(;u;u&=u-1)b^=1;return b};
 const erased=edges.reduce((s,[a,b],i)=>s|((shape?(n+1-b<=shape[a-1]):(a+n+1-b<=h+1))?1<<i:0),0);
 for(let u=0;u<T;u++){
  const rows=Array(n).fill(0);edges.forEach(([a,b],t)=>{if(u>>t&1)rows[a-1]|=1<<(b-1)});
  let z=1<<n;
  for(let x=1;x<1<<n;x++){
   const i=31-Math.clz32(x&-x);let ok=true;
   for(let j=0;j<=i&&ok;j++)if(parity(rows[j]&x)!==(j===i?1:0))ok=false;
   if(ok)z+=1<<(i+1);
  }
  F[u]=z;
 }
 for(let j=1;j<T;j*=2)for(let k=0;k<T;k+=2*j)for(let l=0;l<j;l++){
  const a=F[k+l],b=F[k+l+j];F[k+l]=a+b;F[k+l+j]=a-b;
 }
 let mass=0;for(let u=1;u<T;u++)if(!(u&erased))mass+=(F[u]/T)**2*2**(-n);
 return mass;
}

function check(n){
 const all=triResidual(n,0,2),D=Array(n).fill(0);
 const gain=(r,c)=>((n+1-r-c)/4-.5)*2**(-(r+c-2))+2**(1-n);
 let tests=0;
 const go=(i,cap)=>{
  if(i===n){let x=all;for(let j=0;j<n;j++)for(let c=1;c<=D[j];c++)x-=gain(j+1,c);
   let y=walsh(n,0,D);if(Math.abs(x-y)>1e-11)throw [n,D,x,y];tests++;return;}
  for(let d=0;d<=Math.min(cap,n-i-1);d++){D[i]=d;go(i+1,d)}
 };go(0,n);return tests;
}
console.log([2,3,4,5,6].map(check));