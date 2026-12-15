function terminal(p,j,b){
 const P=BigInt(p),M=P**BigInt(b),mod=x=>(x%M+M)%M;
 function pow(x,n){let r=1n;while(n){if(n&1n)r=mod(r*x);x=mod(x*x);n>>=1n}return r;}
 const eta=Array.from({length:p},(_,i)=>i?pow(BigInt(i),P**BigInt(b-1)*BigInt(j)):0n);
 const d=j+1,A=[Array(d).fill(1n).concat(1n)];for(let x=0;x<j;x++)A.push(Array.from({length:d},(_,t)=>eta[(t-x+p)%p]).concat(0n));
 const phi=(P-1n)*(M/P);
 for(let i=0;i<d;i++){const a=A.findIndex((row,r)=>r>=i&&row[i]%P);if(a<0)throw Error("failed to lift exact roots");[A[a],A[i]]=[A[i],A[a]];const iv=pow(A[i][i],phi-1n);for(let c=i;c<=d;c++)A[i][c]=mod(A[i][c]*iv);
 for(let r=0;r<d;r++)if(r!==i){const w=A[r][i];for(let c=i;c<=d;c++)A[r][c]=mod(A[r][c]-w*A[i][c]);}}
 const V=Array.from({length:p},(_,x)=>mod(A.reduce((s,r,t)=>s+r[d]*eta[(t-x+p)%p],0n)));
 if(V.slice(0,j).some(x=>x)||V.slice(j).some(x=>x%P===0n))throw Error("wrong support");
 return V.map(String);
}
let tested=0;
for(const p of [3,5,7,11,13,17,19,23,29,31])for(let j=2;j<=p-2;j++)for(let r=1;r<=j+1;r++){
 const c=p-j,delta=(j-1)*r,Q=c*r;if(delta>c)continue;
 if(!(Math.floor((delta-1)/j)<c&&delta-1<p&&Q+2*delta-1<p*p&&2*delta-1<p*(c-1)))throw Error("inequality");
 terminal(p,j,5);tested++;
}
console.log(JSON.stringify({tested,cubic7:terminal(7,3,5),cubic11:terminal(11,3,5),rankTwoCubic7Depth5:2*(3*6+4)}));
