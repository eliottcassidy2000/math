const mod=(x,p)=>(x%p+p)%p;function fact(n){let x=1n;for(let i=2;i<=n;i++)x*=BigInt(i);return x;}function bin(n,k){let x=1n;for(let i=0;i<k;i++)x*=n-BigInt(i);return x/fact(k);}
let checks=0;for(const p0 of [2,3,5,7,11])for(let s=1;s<=3;s++)for(let k=1;k<=8;k++)for(let m=k;m<=k+8;m++){const p=BigInt(p0),q=p**BigInt(s);let factorial=fact(k),v=0;for(;factorial%p===0n;factorial/=p)v++;const M=q**BigInt(k)*p**BigInt(v);for(const u of [1n,1n+p,1n+2n*p]){const values=Array.from({length:k},(_,j)=>(u+q*BigInt(j))**BigInt(m));const D=[];for(let a=values;a.length;a=a.slice(1).map((x,j)=>x-a[j]))D.push(a[0]);
function T(y){let acc=0n,pr=1n;for(let j=0;j<k;j++){const den=q**BigInt(j)*fact(j);if(D[j]%den)throw Error('integrality');acc+=D[j]/den*pr;pr*=y-u-q*BigInt(j);}return acc;}
const c=T(0n),pred=(k%2?1n:-1n)*bin(BigInt(m-1),k-1)*u**BigInt(m);
if(mod(c-pred,p)!==0n||m===k&&mod(c,p)===0n)throw Error('scalar');
for(let z=-3;z<=5;z++){const x=u+q*BigInt(z);if(mod(x**BigInt(m)-T(x),M)!==0n)throw Error('precision');checks++;}}}
for(const N of [3,6,9,12,15,18,21,24,27]){const a=BigInt(N-1),b=-3n-a;const S=j=>a+b**BigInt(j)+3n**BigInt(j);if(S(1)!==0n||mod(S(2)-(-4n*BigInt(N)-6n),9n)||mod(S(4)-(-84n*BigInt(N)-174n),9n))throw Error('deeper');checks++;}
console.log({checks});
