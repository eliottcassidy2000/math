
function costs(B){
 const sieve=new Uint8Array(B+1);for(let i=2;i*i<=B;i++)if(!sieve[i])for(let j=i*i;j<=B;j+=i)sieve[j]=1;
 function P(a,b,c){const S=new Set;const D=4*a*c-b*b;
 for(let y=0;D*y*y<=4*a*B;y++){
  const h=Math.floor(Math.sqrt(4*a*B-D*y*y)),l=Math.ceil((-h-b*y)/(2*a)),r=Math.floor((h-b*y)/(2*a));
  for(let x=l;x<=r;x++){const n=a*x*x+b*x*y+c*y*y;if(n>=2&&!sieve[n])S.add(n);}
 }
 return [...S].sort((a,b)=>a-b);}
 const un=(a,b)=>[...new Set(a.concat(b))].sort((a,b)=>a-b);
 const P0=un(P(1,0,65),P(9,8,9)), Pa=un(P(5,0,13),P(2,2,33)), U=P(3,2,22),V=P(6,2,11);
 let min=Infinity,z;
 for(let i=0;i<=U.length;i++){const p=U[i]??Infinity;let l=0,r=V.length;while(l<r){const k=(l+r)>>1;if(p*V[k]<=B)l=k+1;else r=k;}
 if(i+l<min){min=i+l;z=[i,l,p,V[l]??null];}}
 const already=new Set(P0);let extra=0;for(let j=2;j*j<=B;j++)if(!sieve[j]&&!already.has(j))extra++;
 return {B,P0:P0.length,principalExtra:extra,Pa:Pa.length,nonprincipalExtra:min,cut:z};
}

const assert=require("node:assert/strict");const out=[100,500,2000,10000,40000].map(costs);assert.deepEqual(out.map(a=>[a.P0+a.principalExtra,a.Pa+a.nonprincipalExtra]),[[6,7],[14,17],[42,43],[174,162],[550,539]]);console.log(out);
