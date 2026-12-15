const G=(a,b)=>b?G(b,a%b):a<0n?-a:a;
const f=(a,b=1n)=>{const g=G(a,b);return [a/g,b/g];};
const plus=(x,y)=>f(x[0]*y[1]+y[0]*x[1],x[1]*y[1]), minus=(x,y)=>plus(x,[-y[0],y[1]]), times=(x,y)=>f(x[0]*y[0],x[1]*y[1]), inv=x=>f(x[1],x[0]), lt=(x,y)=>x[0]*y[1]<y[0]*x[1];
function log1to2(x,n=12){
 const z=times(minus(x,f(1n)),inv(plus(x,f(1n)))), z2=times(z,z);let w=z,S=f(0n);
 for(let j=0;j<n;j++){S=plus(S,times(w,f(2n,BigInt(2*j+1))));w=times(w,z2);}
 return [S,plus(S,times(w,times(f(2n,BigInt(2*n+1)),inv(minus(f(1n),z2)))))];
}
const J=f(40833n,8n),log2=log1to2(f(2n)),last=log1to2(times(J,f(1n,4096n)));
const jl=plus(times(f(12n),log2[0]),last[0]),ju=plus(times(f(12n),log2[1]),last[1]);
if(!lt(f(69314n,100000n),log2[0])||!lt(ju,f(853781n,100000n)))throw Error("logs");
const j=inv(J),j2=times(j,j), q=times(f(2n),times(j,j2));
const ell=plus(minus(times(f(3n),f(853781n,100000n)),f(69314n,100000n)),f(1n));
const U=times(f(256n*225n*225n),plus(times(f(2n),j2),times(q,ell)));
if(!lt(U,f(99999n,100000n)))throw Error("square bound");
const D=Array.from({length:15},(_,i)=>BigInt(i+1)).map(L=>{const lambda=L+224n;return [String(lambda),String(lambda**5n),String((4537n*lambda+199n)/200n)];});
console.log(JSON.stringify({strict:U.map(String),maxTap:"at lambda=225",ledgerExamples:D.slice(0,2)}));
