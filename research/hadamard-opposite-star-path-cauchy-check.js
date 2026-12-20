const fact=[1n];for(let j=1;j<=105;j++)fact[j]=BigInt(j)*fact[j-1];
const bin=(a,b)=>fact[a]/(fact[b]*fact[a-b]);
let checked=0;for(let m=1;m<=14;m++){
const M=1<<m,F=M-1,N=m*(m+1)/2,g=[1n],d=[0],layers=Array(N+1).fill(0n),marg=[new Map(),new Map()];
for(let s=1;s<M;s++){g[s]=0n;d[s]=0;for(let i=0;i<m;i++)if(s>>i&1){d[s]+=i+1;if(i===0||!(s>>(i-1)&1))g[s]+=g[s^(1<<i)^(i===0?0:1<<(i-1))];}}
for(let s=0;s<M;s++){const c=F^s,v=g[s]*g[c];layers[d[s]]+=v;let p=1n,q=1n;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(((s>>i)^(s>>j))&1){p*=BigInt(i+j+2);q*=BigInt(j-i);}
if(v*bin(N,d[s])*q!==p*g[F])throw Error('cross product');
for(let parity=0;parity<2;parity++){let key=0,t=0;for(let i=parity;i<m;i+=2)key|=(s>>i&1)<<t++;const a=marg[parity];a.set(key,(a.get(key)||0n)+v*bin(N,d[s]));}checked++;
}
if(layers.some(v=>v!==g[F]))throw Error('layer');
for(let parity=0;parity<2;parity++){const k=Math.floor((m+1-parity)/2),q=g[F]*2n**BigInt(N-k),a=marg[parity];if(a.size!==2**k||[...a.values()].some(v=>v!==q))throw Error('parity');}
}console.log(checked+' shapes and both exact parity marginals at m=1..14');