const A=[0,2,15,18,29,32,54,65],B=[0,2,14,20,27,33,54,65],P=[];
const gt=(a,b)=>a[0]*b[1]>b[0]*a[1],eq=(a,b)=>!gt(a,b)&&!gt(b,a),mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],I=[1n,1n];
for(let p=11;p<=130;p+=2){
 let q=3;for(;q*q<=p;q+=2)if(p%q===0)break;if(q*q<=p)continue;
 const X=[...new Set(A.map(x=>x%p))],Y=[...new Set(B.map(x=>x%p))],c=Array(p).fill(0);
 for(const x of X)for(const y of Y)c[(x-y+p)%p]++;
 const K=c.reduce((s,v,i)=>s+v*c[(p-i)%p],0),M=c.reduce((s,v)=>s+v*v,0),D=(p-X.length)**2*(p-Y.length)**2,Z=(X.length*Y.length)**2;
 P.push({p,R:[BigInt(D+p*K-Z),BigInt(D)],rho:[BigInt(p*K-Z),BigInt(p*M-Z)]});
}
const neg=P.filter(t=>gt(I,t.R)),pos=P.filter(t=>gt(t.R,I)),N=neg.filter(t=>t.p!==11).reduce((a,t)=>mul(a,t.R),I),largest=pos.reduce((a,t)=>gt(a,t.R)?a:t.R,I);
if(neg.map(x=>x.p).join()!=="11,13,19,41"||!gt(N,[924n,1000n]))throw Error("veto");
const hi=[281n,403n],lo=[-5n,6n];
if(P.filter(x=>eq(x.rho,hi)).map(x=>x.p).join()!=="61"||P.filter(x=>eq(x.rho,lo)).map(x=>x.p).join()!=="11"||P.some(x=>gt(x.rho,hi)||gt(lo,x.rho)))throw Error("extremal local correlations");
if(neg.some((u,i)=>neg.slice(i+1).some(v=>gt(mul(u.rho,v.rho),hi))))throw Error("two negatives");
const pairs=pos.flatMap((a,i)=>pos.slice(i+1).filter(b=>gt(mul(mul(a.R,b.R),N),I)).map(b=>a.p+"/"+b.p));
if(pairs.join()!=="17/23,17/29,17/43"||gt(mul(largest,N),I)||!gt(I,mul(mul(largest,[100006n,100000n]),N)))throw Error("certificates");

console.log('Exact sign and correlation checks passed.');
