'use strict';
console.log((()=>{
const pow=(p,k)=>p**k, gd=(a,b)=>b?gd(b,a%b):a;
const divisors=m=>Array.from({length:m},(_,i)=>i+1).filter(i=>m%i===0);
const mu=m=>{let x=1;for(let p=2;p<=m;p++)if(m%p===0){m/=p;if(m%p===0)return 0;x=-x}return x};
const rs=(d,x)=>divisors(gd(d,x)).reduce((s,e)=>s+e*mu(d/e),0);
const val=n=>{let v=0;while(n&&n%2===0){n/=2;v++}return v};
const bp=e=>{let b=2;while(e%b)++b;let z=e;while(z%b===0)z/=b;return z===1?b:0};
const nu=p=>p%4===1?val(p-1):1+val(p+1);
const MOD=2n**30n,norm=x=>((x%MOD)+MOD)%MOD;
function inv(x){let a=x,b=MOD,u=1n,v=0n;while(b){let d=a/b;[a,b]=[b,a%b];[u,v]=[v,u-d*v]}return norm(u)}
function order(x){if(!x)return 30;let n=0;while((x&1n)===0n){n++;x>>=1n}return n}
function smith(R){
 let A=R.map(r=>r.map(x=>norm(BigInt(x)))),n=A.length,out=[];
 for(let i=0;i<n;i++){
  let k=i,l=i,w=order(A[i][i]);
  for(let j=i;j<n;j++)for(let m=i;m<n;m++){let z=order(A[j][m]);if(z<w){k=j;l=m;w=z}}
  if(w===30)throw Error("precision");
  [A[i],A[k]]=[A[k],A[i]];for(let j=0;j<n;j++)[A[j][i],A[j][l]]=[A[j][l],A[j][i]];
  let u=inv(A[i][i]>>BigInt(w));for(let j=i;j<n;j++)A[i][j]=norm(A[i][j]*u);
  for(let j=i+1;j<n;j++){let c=A[j][i]>>BigInt(w);for(let z=i;z<n;z++)A[j][z]=norm(A[j][z]-c*A[i][z]);}
  out.push(w);
 }return out.filter(Boolean)
}
function test(m,k){
 const ds=divisors(m),cols=ds.flatMap(d=>Array.from({length:k},(_,l)=>[d,l])),R=[],want=Array.from({length:k},(_,i)=>i+1);
 for(let j=0;j<=k;j++)R.push(cols.map(([d,l])=>rs(2**j,2**(k-l))).concat(rs(2**j,1)));
 for(const e of ds.slice(1)){
  const p=bp(e),t=p?Math.min(nu(p),k):k;
  for(let j=0;j<k;j++){
   const c=j===1||j>=t?2:1;
   R.push(cols.map(([d,l])=>c*rs(e,m/d)*rs(2**j,2**(k-1-l))).concat(0));
  }
  for(let a=1;a<k;a++)want.push(a+(a>=t-1?1:0))
 }
 const obs=smith(R),expected=want.sort((a,b)=>a-b);
 if(obs.join()!==expected.join())throw Error(JSON.stringify({m,k,obs,expected}));
 return {m,k,obs};
}
return [1,3,5,9,15,21,25,45].flatMap(m=>[2,3,4,5].map(k=>test(m,k)));

})());
