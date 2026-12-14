const decode=(x,k)=>Array.from({length:k},(_,i)=>Math.floor(x/3**i)%3);
const encode=x=>x.reduceRight((r,y)=>3*r+y,0);
function calc(k,S,weights){
 const V=3**k,N=3*V,pv=Array.from({length:V},(_,x)=>decode(x,k)),P=new Map();
 function pivot(m){while(m){let b=m&-m;if(P.has(b))m^=P.get(b);else{P.set(b,m);break;}}}
 for(let x=0;x<V;x++)for(let t of S){
  const y=encode(pv[x].map((v,i)=>(v+t[i])%3)),z=encode(pv[x].map((v,i)=>(v+2*t[i])%3));
  pivot((1n<<BigInt(x))^(1n<<BigInt(V+y))^(1n<<BigInt(2*V+z)));
 }
 const dim=N-P.size;
 if(!weights){if(dim!==2)throw Error([k,dim]);return {N,dim};}
 if(dim!==2+2*k)throw Error([k,dim]);const h=new Map(),target=new Map();
 for(let j=0;j<V;j++)for(let c=0;c<4;c++){
   let a=[c&1,c>>1,(c&1)^(c>>1)], weight=0;
   const C=decode(j,k),active=C.filter(Boolean).length;
   for(let part=0;part<3;part++)for(let x=0;x<V;x++){
     let v=a[part];for(let i=0;i<k;i++)if(C[i])v^=+((pv[x][i]+C[i]-1+[1,2,0][part])%3!==0);
     weight+=v;
   }
   const pred=(N-(c? -1:3)*(-1)**active*3**(k-active))/2;
   if(weight!==pred)throw Error([k,j,c,weight,pred]);
   h.set(weight,(h.get(weight)||0)+1);
 }
 // Each active dimension also has the third nonzero coefficient, encoded as 3 below.
 for(let m=0,bin=1;m<=k;m++){
   for(let c=0;c<2;c++){const w=(N-(c? -1:3)*(-1)**m*3**(k-m))/2;
     target.set(w,(target.get(w)||0)+bin*3**m*(c?3:1));}
   bin=bin*(k-m)/(m+1);
 }
 if([...target.values()].reduce((a,b)=>a+b,0)!==2**dim)throw Error('mass');
 // Explicitly enumerate all coefficient patterns for a second weight check.
 const observed=new Map();for(let j=0;j<4**k;j++)for(let c=0;c<4;c++){
  let a=[c&1,c>>1,(c&1)^(c>>1)], weight=0;
  for(let part=0;part<3;part++)for(let x=0;x<V;x++){
   let v=a[part];for(let i=0;i<k;i++){const r=(j>>(2*i))&3;if(r)v^=+((pv[x][i]+r-1+[1,2,0][part])%3!==0);}
   weight+=v;
  }
  observed.set(weight,(observed.get(weight)||0)+1);
 }
 for(const [w,count] of target)if(observed.get(w)!==count)throw Error([k,w,count,observed.get(w)]);
 return {N,dim,minimum:Math.min(...[...observed.keys()].filter(Boolean))};
}
const out=[];for(let k=1;k<=5;k++)out.push(calc(k,Array.from({length:1<<k},(_,m)=>Array.from({length:k},(_,i)=>(m>>i)&1)),true));
const D=Array.from({length:9},(_,m)=>[m%3,Math.floor(m/3),(m%3)**2%3+(Math.floor(m/3)**2)%3]);
for(const t of D)t[2]%=3;
out.push(calc(3,D,false));console.log(out);
