"use strict";
const ok=(x,s)=>{if(!x)throw Error(s);};
function C(x,b=10n,e=3n){let z=0n;while(x){z+=(x%b)**e;x/=b;}return z;}
function period(B,r){
 const M=B-1n,K=M**(r-1n),N=M**r;
 let R=1n,W=0n,V=0n;const counts=Array(Number(B)).fill(0n);
 for(let i=0n;i<K;i++){
   const d=B*R/N;R=B*R%N;counts[Number(d)]++;W+=C(d);V+=d**3n;
   ok((R===1n)===(i+1n===K),"exact return");
 }
 const sign=r%2n?1n:-1n,Q=(K-sign)/B,d0=r%2n?1:Number(B-2n);
 ok(counts.every((v,j)=>v===Q+(j===d0?sign:0n)),"frequency");
 const W0=counts.reduce((s,v,j)=>s+v*C(BigInt(j)),0n);
 ok(W===W0,"weight");
 return [K,W,V].map(String);
}
for(const B of [4n,10n,16n,20n])for(let r=2n;r<=4n;r++)period(B,r);
const p2=period(1000n,2n),p3=period(1000n,3n);
ok(p2[1]==="605530"&&p3[1]==="606285001","decimal cubic weights");
function basin(n){let a=[],m=new Map;while(!m.has(n)){m.set(n,a.length);a.push(n);n=C(n);}return a.slice(m.get(n)).reduce((a,b)=>a<b?a:b);}
const rep=[1,55,136,153,160,370,371,407,919];
const witness=[605530n,606285001n].map(S=>{
 let m={};for(let i=1n;i<=200n;i++){let a=String(basin(i*S));if(!m[a])m[a]=Number(i);}
 ok(Object.keys(m).length===9,"all decimal basins");return rep.map(a=>m[a]);
});
for(let k=1n;k<=40n;k++){
 const B=10n**k;
 ok(C((B-1n)**2n)===729n*k-216n&&C((B-1n)**3n)===1458n*k-378n,"denominator formulas");
}
console.log({p2,p3,rep,witness});
