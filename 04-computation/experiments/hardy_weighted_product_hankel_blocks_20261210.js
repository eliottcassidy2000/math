"use strict";
const assert=(x,m)=>{if(!x)throw Error(m);};
const prime=x=>{for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;};
let P=100801;while(!prime(P))P+=360;
const mod=x=>((x%P)+P)%P;
function pow(x,e,p=P){let y=1;for(;e;e=Math.floor(e/2),x=x*x%p)if(e%2)y=y*x%p;return y;}
function order(x,m){let y=1,k=0;do{y=y*x%m;k++;}while(y!==1);return k;}
const root=Array.from({length:P-2},(_,i)=>i+2).find(x=>order(x,P)===P-1);
function rank(A,pp=P){
 const md=x=>((x%pp)+pp)%pp;
 A=A.map(r=>r.slice());let i=0;
 for(let j=0;j<A[0].length;j++){
  const k=A.findIndex((r,h)=>h>=i&&r[j]);if(k<0)continue;
  [A[k],A[i]]=[A[i],A[k]];const c=pow(A[i][j],pp-2,pp);
  for(let h=i+1;h<A.length;h++)if(A[h][j]){
   const z=A[h][j]*c%pp;
   for(let a=j;a<A[0].length;a++)A[h][a]=md(A[h][a]-z*A[i][a]);
  }i++;
 }
 return i;
}
let checked=0,intersections=0,actions=0,seed=447023;
for(const [p,n] of [[2,1],[2,2],[2,3],[2,4],[3,2],[3,3],[5,2]]){
 const N=p**n,X=Array.from({length:N},(_,i)=>i), units=X.filter(x=>x%p);
 function val(x){if(!x)return n;let i=0;while(x%p===0){x/=p;i++;}return i;}
 const strata=Array.from({length:n+1},(_,i)=>X.filter(x=>val(x)===i));
 let chars=[];
 if(p===2&&n>=3){
  const h=2**(n-2), om=pow(root,(P-1)/h);
  for(let a=0;a<2;a++)for(let b=0;b<h;b++){
   const v=[];for(let e=0;e<2;e++)for(let j=0;j<h;j++){
    const u=pow(5,j,N);v[e?N-u:u]=mod((a&&e?-1:1)*pow(om,(b*j)%h));
   }chars.push(v);
  }
 }else{
  const m=units.length,g=units.find(x=>order(x,N)===m),om=pow(root,(P-1)/m);
  for(let a=0;a<m;a++){const v=[];for(let j=0;j<m;j++)v[pow(g,j,N)]=pow(om,(a*j)%m);chars.push(v);}
 }
 const cond=chars.map(v=>v.filter(Boolean).every(c=>c===1)?0:
  Array.from({length:n},(_,i)=>i+1).find(c=>units.every(u=>u%p**c!==1||v[u]===1)));
 function info(f){
  const moment=chars.map((v,k)=>Array.from({length:n},(_,s)=>{
   if(cond[k]>n-s)return 0;
   let a=0;for(let u=1;u<p**(n-s);u++)if(u%p)a=mod(a+f[p**s*u]*v[u]);
   return a;
  }));
  const top=moment.map((M,k)=>M.reduce((t,x,i)=>{
   const target=k===0?mod(f[0]*strata[i].length):0;
   return x!==target?i:t;
  },-1));
  return {top,moment,zero:f[0]!==0};
 }
 let prev=null;
 for(let k=0;k<50;k++){
  const raw=X.map(x=>{
   seed=(Math.imul(seed,1664525)+1013904223)>>>0;
   switch(k%5){case 0:return Number(val(x)>=k%(n+1));
    case 1:return Number(x===k%N);case 2:return (seed>>>26)%5-2;
    case 3:return val(x)===k%n?((seed>>>27)%4):0;
    default:return val(x)===k%n?1:((seed>>>29)===0?1:0);}
  }).map(mod);
  const A=X.map(x=>X.map(y=>raw[x*y%N])), {top:a,moment,zero}=info(raw);
  assert(rank(A)===a.reduce((r,x)=>r+x+1,Number(zero)),"rank");
  if(prev){
   const common=a.reduce((r,v,i)=>r+1+Math.min(v,prev.a[i]),Number(zero&&prev.zero));
   assert(rank(A)+rank(prev.A)-rank([...A,...prev.A])===common,"intersection");intersections++;
  }
  prev={A,a,zero};checked++;
  chars.forEach((v,k)=>{
   for(let j=0;j<=n;j++){
    if((k!==0&&j===n)||cond[k]>n-j)continue;
    const input=strata[j].map(y=>k===0?1:v[y/p**j]);
    for(const x of X){
     const i=val(x),s=i+j;
     let predicted=0;
     if(s>=n){if(k===0)predicted=mod(raw[0]*strata[j].length);}
     else if(cond[k]<=n-s)predicted=mod(moment[k][s]*p**i*pow(v[x/p**i],P-2)%P);
     const seen=strata[j].reduce((z,y,l)=>mod(z+A[x][y]*input[l]),0);
     assert(seen===predicted,"character action");actions++;
    }
   }
  });
 }
}
console.log(JSON.stringify({modulus:P,checked,intersections,actions}));

let divisibility=0;
for(const [p,n] of [[2,1],[2,2],[2,3],[2,4],[2,5],[3,1],[3,2],[3,3],[3,4],[5,1],[5,2],[5,3],[7,1],[7,2]]){
 const N=p**n,X=Array.from({length:N},(_,i)=>i);
 for(let rep=0;rep<3;rep++){
  const f=new Set([0]);
  for(let i=0;i<(p===2?n-1:n);i++){
   let u=1+(Math.imul(rep+19,25513+i*53)>>>0)%(p**(n-i)-1);
   if(u%p===0)u++;f.add(u*p**i);
  }
  const M=X.map(x=>X.map(y=>Number(f.has(x*y%N))));
  const expected=(p**(n+1)+(n%2?p:1))/(p+1);
  assert(rank(M,p)===expected,"p-primary nonunit count");
  if(p===5||p===7)assert(rank(M,p-2)===N-1,"tame torsion count");
  divisibility++;
 }
}
console.log(JSON.stringify({divisibility}));
