const mod=(x,m)=>(x%m+m)%m;function pow(a,e,m){let r=1n;for(;e;e>>=1n,a=a*a%m)if(e&1n)r=r*a%m;return r;}
const rep=(a,p,s)=>pow(a,p**BigInt(s),p**BigInt(s+1));
function w(a,p,s){let m=p**BigInt(s+1);for(let i=0;i<s;i++)a=mod(a-p**BigInt(i)*rep(mod(a/p**BigInt(i),p),p,s),m);return mod(a/p**BigInt(s),p);}
let c=0;for(const p of [2n,3n,5n,7n,11n])for(let s=1;s<=7;s++){let m=p**BigInt(s+1),P=p**BigInt(s);for(let b=0n;b<p;b++)for(let t=0n;t<p;t++){let y=rep(t,p,s),a=mod(b*P*y,m);if(a%P!==0n||w(a,p,s)!==mod(b*pow(t,P,p),p))throw Error("Witt shear");c++;}}
console.log({c});