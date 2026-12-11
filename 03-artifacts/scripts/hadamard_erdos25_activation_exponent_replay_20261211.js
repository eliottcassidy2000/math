const gcd=(a,b)=>b?gcd(b,a%b):a;
const tau=a=>Array.from({length:a},(_,j)=>j+1).filter(x=>a%x===0).length;
const lcm=(a,b)=>a/gcd(a,b)*b;
let rng=17;const roll=n=>{rng=(Math.imul(rng,1664525)+1013904223)>>>0;return (rng>>>8)%n;};
for(let k=0;k<256;k++){
 const ps=k%2?[3,5,7]:[3,5,7,11],r=ps.length,d=ps.reduce((a,b)=>a*b,1);
 const A=[];
 const B=1+roll(11);
 for(let i=0;i<r;i++)for(let a=1;a<=B;a++)if(gcd(d,a)===1&&roll(3)>0){
   const m=d/ps[i]*a;A.push({i,a,m,x:roll(m)});
 }
 const L=A.reduce((l,z)=>lcm(l,z.a),1),H=Array.from({length:B},(_,i)=>1/(i+1)).reduce((a,b)=>a+b,0);
 const totals=new Float64Array(d);let count=0,sumK=0,sumK2=0,cross=0;
 for(let x=0;x<d*L;x++){
   const hits=Array(r).fill(0);
   for(const z of A)if(x%z.m===z.x)hits[z.i]++;
   const j=hits.reduce((a,b)=>a+b,0);
   if(j){totals[x%d]++;count++;}
   sumK+=j;sumK2+=j*j;
   for(let i=0;i<r;i++)for(let t=i+1;t<r;t++)cross+=hits[i]*hits[t];
 }
 let step=1;
 for(const p of ps){
   // x modulo d: a p-fiber is x modulo d/p, so remove its exact average.
   const s=d/p;
   for(let a=0;a<s;a++){
     let v=0;for(let j=0;j<p;j++)v+=totals[a+j*s];
     v/=p;for(let j=0;j<p;j++)totals[a+j*s]-=v;
   }
 }
 const energy=totals.reduce((a,x)=>a+x*x,0)/(d*L*L),density=count/(d*L);
 const K=Math.max(1,...A.map(z=>tau(z.a)))*H,u0=K*(1+(r-1)/ps[0]),u1=K*(r-1)/ps[0];
 if(sumK2>u0*sumK+1e-6||cross>u1*sumK/2+1e-6||energy>(r-1)*u0*u1*density/2+1e-9||energy>(r-1)*cross/(d*L)+1e-9)throw Error(k);
}
console.log('256 CRT blocks checked');
