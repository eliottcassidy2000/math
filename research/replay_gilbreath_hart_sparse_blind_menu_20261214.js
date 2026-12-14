// Small integer replay (all tested products are below 2^53).
(()=>{
const result=(()=>{
function divisors(n){let a=[];for(let j=1;j*j<=n;j++)if(n%j===0){a.push(j);if(j*j<n)a.push(n/j);}return a;}
const g=(a,b)=>b?g(b,a%b):a;
const isq=x=>Math.floor(Math.sqrt(x));
function center(z){const a=isq(z);return a*a===z?a:a+1;}
const Y=300,P=[];
for(let x=Y;x<=2*Y;x++){let p=true;for(let j=2;j*j<=x;j++)if(x%j===0){p=false;break;}if(p)P.push(x);}
let cases=0,hits=0,heavy=0,bad=0,miss=0,peak=0;
for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
 const q=P[i],r=P[j],N=q*r;
 let yes=false;
 for(const k of [1,2,3,4,5,8,12,24,36,60,121,q,4*q,4*N])
 for(const t of [0,1,2,4,8,16,32,64,128,256,512]){
  const a=center(k*N)+t,w=a*a-k*N,b=isq(w);
  const h=b*b===w&&[g(N,a-b),g(N,a+b)].some(d=>1<d&&d<N);
  let s=false;
  for(const v of divisors(k)){
   const u=k/v;
   if(u*q+v*r!==2*a)continue;
   if([g(N,u*q),g(N,v*r)].some(d=>1<d&&d<N))s=true;
  }
  if(h!==s)bad++;
  if(h){hits++;if(k>=q)heavy++;}
  cases++;
 }
 const B=Math.ceil(Y**(1/3));
 for(let v=1;v<=B;v++){
   const u=Math.round(v*r/q);
   if(Math.abs(u*q-v*r)*B>q)continue;
   const k=4*u*v, t=u*q+v*r-center(k*N);
   if(t<0||t>Y/(B*B*Math.sqrt(k))*2+1e-9)throw Error("offset");
   yes=true;peak=Math.max(peak,t);break;
 }
 if(!yes)miss++;
}
return {cases,hits,heavy,bad,miss,peak,pairs:P.length*(P.length-1)/2};
})();
if(result.bad||result.miss)throw Error(JSON.stringify(result));
console.log(result);
})();
