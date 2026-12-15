// Run with node. Exact finite replay for the marked integral height laws.
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>b===0n?abs(a):gcd(b,a%b);
const det=(a,b)=>a[0]*b[1]-a[1]*b[0];
const val=(x,p)=>{if(!x)return Infinity;let a=0;while(x%p===0n){x/=p;a++}return a};
const B=[[0,1],[0,2],[1,2]],P=[2n,3n,5n];
function check(ok){if(!ok)throw Error("failed")}
let boards=0, probes=0;
for(let k=0;k<15625;k++){
 let x=k;
 const A=Array.from({length:3},()=>Array.from({length:2},()=>{let y=(x%5)-2;x=Math.floor(x/5);return BigInt(y)}));
 const d=B.map(([i,j])=>det(A[i],A[j]));
 let j=d.findIndex(x=>x!==0n); if(j<0)continue;
 boards++;
 const [a,b]=B[j], m=3-a-b;
 // Anchor and two single exchanges reconstruct the missing column.
 for(let c=0;c<2;c++)check(d[j]*A[m][c]===det(A[m],A[b])*A[a][c]+det(A[a],A[m])*A[b][c]);
 const gram=A.reduce(([u,v,w],[x,y])=>[u+x*x,v+x*y,w+y*y],[0n,0n,0n]);
 check(gram[0]*gram[2]-gram[1]**2n===d.reduce((s,x)=>s+x*x,0n));
 for(let t=0;t<3;t++)for(let L=0;L<=3;L++)for(const p of P){
   const S=A.map((a,i)=>a.map(x=>x*(B[t].includes(i)?1n:p**BigInt(L))));
   const local=val(B.map(([i,j])=>det(S[i],S[j])).reduce(gcd,0n),p);
   check(Math.min(local,L)===Math.min(val(d[t],p),L)); probes++;
 }
}
for(let m=2;m<=5;m++){
 const Q=[2n,3n,5n,7n,11n].slice(0,m);
 const A=Q, C=[Q.reduce((x,y)=>x*y,1n),...Q.slice(1).map(()=>1n)];
 for(const p of Q)check(A.map(x=>val(x,p)).sort().join()===C.map(x=>val(x,p)).sort().join());
 for(let mask=0;mask<1<<m;mask++)check(A.some(a=>Q.every((p,i)=>!(mask>>i&1)||a%p))===(mask<(1<<m)-1));
}
console.log(JSON.stringify({boards,probes,pairedExamples:4}));